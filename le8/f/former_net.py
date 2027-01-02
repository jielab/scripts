"""train_transformer is CUDA-only. evaluate_predictions has no optimizer and runs frozen inference on CPU."""
import sys,json,time,copy,os,argparse,tempfile,re
from pathlib import Path
import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

class LE8Former(nn.Module):
    """Eight typed pillar tokens + context + optional genetic and visit updates."""
    def __init__(self,widths,cov,pgs,im,history,penalty,width=16):
        super().__init__()
        self.widths=widths
        self.enc=nn.ModuleList([nn.Linear(k,width) for k in widths])
        self.identity=nn.Parameter(torch.randn(1,len(widths),width)*.12)
        self.context=nn.Linear(cov,width)
        self.gene=nn.Linear(1,width) if pgs else None
        self.scan=nn.Linear(im,width) if im else None
        self.history=nn.Linear(history,width) if history else None
        self.elapsed=nn.Linear(2,width)
        self.decay=nn.Parameter(torch.zeros(width)-2)
        self.attn=nn.ModuleList([nn.TransformerEncoderLayer(width,2,width*2,
                    dropout=.1,activation='gelu',batch_first=True,norm_first=True) for _ in range(2)])
        self.readout=nn.Sequential(nn.LayerNorm(width),nn.Linear(width,1))
        self.direct=nn.Linear(sum(widths)+cov+int(pgs)+im+history,1)
        if penalty:self.pen=nn.Parameter(torch.full((penalty,),-2.5))
        else:self.register_parameter('pen',None)
    def forward(self,x,c,g,img,h,dt,penalty):
        xs=x.split(self.widths,dim=1)
        a=torch.stack([f(t) for t,f in zip(xs,self.enc)],1)+self.identity
        # Persist baseline information until the index date and encode its age.
        time=self.elapsed(torch.cat([dt/10,torch.log1p(dt)],1))[:,None,:]
        a=a*torch.exp(-F.softplus(self.decay)*dt[:,:,None])+time
        tokens=[self.context(c)[:,None,:],a]
        if self.gene is not None:tokens.append(self.gene(g)[:,None,:])
        z=self.attn[0](torch.cat(tokens,dim=1))
        updates=[z]
        if self.scan is not None:updates.append(self.scan(img)[:,None,:])
        if self.history is not None:updates.append(self.history(h)[:,None,:])
        z=self.attn[1](torch.cat(updates,dim=1))
        eta=self.readout(z[:,0])+self.direct(torch.cat((x,c,g,img,h),1))
        if self.pen is not None:eta=eta+penalty@F.softplus(self.pen)[:,None]
        return eta[:,0]

def probe_cuda():
    """Fail fast on the compute host if kernels for this GPU are unavailable."""
    if not torch.cuda.is_available() or torch.cuda.device_count()!=1:
        raise SystemExit('train_transformer requires exactly one visible CUDA GPU. Check the ai environment, LSF allocation or CUDA_VISIBLE_DEVICES. CPU training disabled.')
    print('[LE8-Former] GPU:',torch.cuda.get_device_name(0),'torch:',torch.__version__,
          'CUDA:',torch.version.cuda,'Python:',sys.executable,flush=True)
    net=LE8Former([1]*8,2,True,2,2,1).cuda()
    def x(p):
        return torch.ones(4,p,device="cuda")
    z=net(x(8),x(2),x(1),x(2),x(2),x(1),x(1))
    z.sum().backward()
    torch.cuda.synchronize()
    if not torch.isfinite(z).all().item():
        sys.exit('CUDA preflight failed: non-finite LE8-Former output')
    print('[LE8-Former] CUDA forward and backward OK',flush=True)


def train_one(inputs,arch,sets,y,w,o):
    if o.get('device')!='cuda' or not torch.cuda.is_available() or torch.cuda.device_count()!=1:
        raise RuntimeError('Training requires a single visible CUDA GPU')
    start=time.perf_counter()
    torch.manual_seed(o['seed'])
    machine=torch.device('cuda')
    net=LE8Former(*arch).to(machine)
    if o.get('uniform',False):
        # Zero both queries and keys. Their gradients vanish identically,
        # keeping softmax weights uniform with the same value/FFN capacity.
        with torch.no_grad():
            for block in net.attn:
                attn=block.self_attn
                attn.in_proj_weight[:2*attn.embed_dim].zero_()
                attn.in_proj_bias[:2*attn.embed_dim].zero_()
    tensors=[torch.as_tensor(x,device=machine,dtype=torch.float32) for x in inputs]
    fit,tune,cal,test=[torch.as_tensor(a,device=machine) for a in sets]
    target=torch.as_tensor(y,device=machine,dtype=torch.float32)
    weight=torch.as_tensor(w,device=machine,dtype=torch.float32)
    assert torch.isnan(target[cal]).all() and torch.isnan(target[test]).all()
    opt=torch.optim.AdamW(net.parameters(),lr=.002,weight_decay=.01)
    def score(i):
        return net(*(value[i] for value in tensors))
    def loss(i):
        return (F.binary_cross_entropy_with_logits(score(i),target[i],reduction='none')*weight[i]).sum()/weight[i].sum().clamp_min(1.e-8)
    best=None
    for e in range(o['epochs']):
        net.train()
        for i in fit[torch.randperm(len(fit),device=machine)].split(o['batch']):
            opt.zero_grad(set_to_none=True)
            v=loss(i)
            v.backward()
            nn.utils.clip_grad_norm_(net.parameters(),1.,error_if_nonfinite=True)
            opt.step()
        net.eval()
        with torch.no_grad():
            z=score(tune)
            val=float((F.binary_cross_entropy_with_logits(z,target[tune],reduction='none')*weight[tune]).sum()/weight[tune].sum())
        if not np.isfinite(val):raise FloatingPointError('Non-finite tuning loss')
        if best is None or val<best[0]-1e-6:best=(val,e,copy.deepcopy(net.state_dict()))
        if e-best[1]>=o['patience']:break
    net.load_state_dict(best[2]);net.eval()
    log=dict(epoch=best[1]+1,epochs_run=e+1,tune_loss=best[0],seconds=time.perf_counter()-start,
             parameters=sum(p.numel() for p in net.parameters()),device=str(machine),torch=str(torch.__version__),
             threads=torch.get_num_threads(),hardware=torch.cuda.get_device_name(0))
    if net.pen is not None:log.update({'penalty_'+str(k):float(v) for k,v in enumerate(F.softplus(net.pen).detach().cpu())})
    state={k:v.detach().cpu().contiguous() for k,v in net.state_dict().items()}
    if not all(torch.isfinite(v).all() for v in state.values()):raise FloatingPointError('Nonfinite checkpoint')
    return state,log

@torch.inference_mode()
def predict(inputs,arch,sets,o,model,permute):
    net=LE8Former(*arch)
    if model['arch']!=arch:raise ValueError('Saved architecture differs from the fold input')
    net.load_state_dict(model['state_dict'],strict=True)
    net.eval()
    tensors=[torch.as_tensor(x,dtype=torch.float32) for x in inputs]
    cal,test=[torch.as_tensor(a,dtype=torch.long) for a in sets[2:]]
    def scores(ids,swap=None):
        if swap:
            j,sl=swap
            other=ids[torch.as_tensor(np.random.default_rng(o['seed']+241).permutation(len(ids)))]
        output=[]
        for start in range(0,len(ids),2048):
            idx=ids[start:start+2048]
            data=[v[idx] for v in tensors]
            if swap:
                data[j][:,sl]=tensors[j][other[start:start+2048],sl]
            output.append(net(*data))
        return torch.cat(output).numpy()
    ans={'cal':scores(cal),'test':scores(test)}
    if permute:
        b=0
        for j,width in enumerate(arch[0]):
            ans['perm_'+str(j)]=scores(test,(0,slice(b,b+width)))
            b+=width
        for j,label in [(2,'PGS'),(3,'IDP'),(4,'history'),(6,'tail')]:
            if inputs[j].shape[1]:ans['perm_'+label]=scores(test,(j,slice(None)))
    return ans

def fold_data(folder):
    config=json.loads((folder/'settings.json').read_text())
    if config['device']!='cuda':raise ValueError('Non-CUDA training configuration is forbidden')
    with np.load(folder/'common.npz',allow_pickle=False) as s:
        sets=[s[k] for k in ('fit','tune','calibrate','test')]
        y,w,c,g,dt=[s[k] for k in ('y','w','c','g','dt')]
    if not np.array_equal(np.sort(np.concatenate(sets)),np.arange(len(y))):
        raise ValueError('Fold sets must partition the cohort')
    hidden=np.r_[sets[2],sets[3]]
    if np.isfinite(y[hidden]).any() or (w[hidden]!=0).any():raise ValueError('Held-out label exposure')
    empty=np.empty((len(y),0),np.float32)
    for a in config['designs']:
        key=a['name']
        if not re.fullmatch('[A-Za-z0-9_]+',key):raise ValueError('Invalid design name')
        with np.load(folder/(key+'.npz'),allow_pickle=False) as d:
            x,img,h,pen=[d[k] for k in ('x','img','h','pen')]
        arch=[a['widths'],c.shape[1],a['pgs'],img.shape[1],h.shape[1],pen.shape[1]]
        inputs=(x,c,g if a['pgs'] else empty,img,h,dt,pen)
        yield a,inputs,arch,sets,y,w,dict(config,uniform=a.get('uniform',False))

def train_fold(folder,stage,identity):
    from accelerator import digest,write_json
    models={}
    for a,x,arch,sets,y,w,cfg in fold_data(folder):
        state,log=train_one(x,arch,sets,y,w,cfg)
        models[a['name']]=dict(arch=arch,state_dict=state,training=log)
        print('[train_transformer]',identity['trait'],identity['fold'],a['name'],'best epoch',log['epoch'],flush=True)
    # Tensor-only state_dict plus primitive metadata. No participants, logits or optimizer.
    file=stage/'weights.pt'
    torch.save(dict(identity=identity,models=models),file)
    write_json(stage/'complete.json',dict(identity=identity,weights=digest(file),models=list(models)))

def score_fold(folder,checkpoint,target,identity):
    content=torch.load(checkpoint/'weights.pt',map_location='cpu',weights_only=True)
    if content['identity']!=identity:raise ValueError('Wrong checkpoint for this fold')
    target.mkdir(parents=True)
    logs=[]
    for a,x,arch,sets,y,w,cfg in fold_data(folder):
        key=a['name']
        model=content['models'][key]
        log=model['training']
        if log['device']!='cuda':raise ValueError('A GPU-trained model is required')
        values=predict(x,arch,sets,cfg,model,a['permute'])
        np.savez(target/(key+'.out.npz'),**values)
        logs.append(dict(model=key,**log))
    (target/'done.json').write_text(json.dumps(logs))

def execute():
    import accelerator as acc
    args=argparse.ArgumentParser()
    args.add_argument('stage',choices=('train_transformer','infer'))
    args.add_argument('--root',type=Path,required=True)
    args.add_argument('--model-root',type=Path,required=True)
    args.add_argument('--traits',required=True)
    args.add_argument('--output',type=Path)
    args.add_argument('--cores',type=int,required=True)
    args.add_argument('--expected',default='')
    o=args.parse_args()
    os.umask(0o077)
    torch.set_num_threads(max(1,min(6,o.cores)))
    torch.set_num_interop_threads(1)
    work=o.root/'train_transformer.GPU'
    if o.stage=='train_transformer':
        work.mkdir(exist_ok=True,parents=True)
        probe_cuda()
    else:
        torch.set_grad_enabled(False)
        if o.output is None:args.error('Inference needs a temporary output directory')
    for y in o.traits.split(','):
        manifest=acc.load_manifest(o.root,y)
        if o.expected and manifest['key']!=o.expected:raise ValueError('Fold inputs changed during assessment')
        for fold in sorted(manifest['folds']):
            ident=acc.identity(manifest,fold)
            dest=acc.checkpoint(o.model_root,ident)
            src=o.root/'prepare_cv_folds'/y/'input'/fold
            if o.stage=='train_transformer' and acc.ready(dest,ident):
                print('[cache]',y,fold,flush=True)
                continue
            if acc.files(src)!=manifest['folds'][fold]:raise ValueError('Incomplete or changed input files: '+str(src))
            if o.stage=='infer':
                if not acc.ready(dest,ident):raise ValueError('Missing or damaged train_transformer weights: '+str(dest))
                score_fold(src,dest,o.output/fold,ident)
                continue
            dest.parent.mkdir(parents=True,exist_ok=True)
            with tempfile.TemporaryDirectory(dir=dest.parent,prefix='.training-') as temp:
                stage=Path(temp)/'ready'
                stage.mkdir()
                train_fold(src,stage,ident)
                if not acc.ready(stage,ident):raise ValueError('Invalid checkpoint')
                if dest.exists():
                    if acc.ready(dest,ident):continue
                    if not (dest/'complete.json').is_file() and not (dest/'weights.pt').is_file():
                        raise FileExistsError('Unmanaged model directory: '+str(dest))
                    dest.rename(dest.with_name(fold+'.invalid-'+str(time.time_ns())))
                stage.rename(dest)
            print('[train_transformer] saved',dest,flush=True)
        if o.stage=='train_transformer':
            acc.record_completed(o.root,y,o.model_root,manifest)

if __name__=='__main__':execute()
