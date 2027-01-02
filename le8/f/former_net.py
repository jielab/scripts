"""PyTorch training worker. Only fit/tune outcomes are visible to this worker."""
import sys,json,time,copy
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

def train_one(inputs,arch,sets,y,w,o,permute):
    start=time.perf_counter()
    torch.manual_seed(o['seed'])
    machine=torch.device(o['device'])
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
    def score(i,swap=None):
        a=[v[i] for v in tensors]
        if swap is not None:
            j,sl,other=swap
            a[j][:,sl]=tensors[j][other,sl]
        return net(*a)
    def loss(i):
        return (F.binary_cross_entropy_with_logits(score(i),target[i],reduction='none')*weight[i]).sum()/weight[i].sum().clamp_min(1.e-8)
    @torch.no_grad()
    def predict(ids,key=None):
        if key is None:return torch.cat([score(i) for i in ids.split(2048)])
        j,sl=key
        r=np.random.default_rng(o['seed']+241).permutation(len(ids))
        other=ids[torch.as_tensor(r,device=machine)]
        return torch.cat([score(i,(j,sl,k)) for i,k in zip(ids.split(2048),other.split(2048))])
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
            z=predict(tune)
            val=float((F.binary_cross_entropy_with_logits(z,target[tune],reduction='none')*weight[tune]).sum()/weight[tune].sum())
        if not np.isfinite(val):raise FloatingPointError('Non-finite tuning loss')
        if best is None or val<best[0]-1e-6:best=(val,e,copy.deepcopy(net.state_dict()))
        if e-best[1]>=o['patience']:break
    net.load_state_dict(best[2]);net.eval()
    ans={'cal':predict(cal).cpu().numpy(),'test':predict(test).cpu().numpy()}
    if permute:
        b=0
        for j,width in enumerate(arch[0]):
            ans['perm_'+str(j)]=predict(test,(0,slice(b,b+width))).cpu().numpy()
            b+=width
        for j,label in [(2,'PGS'),(3,'IDP'),(4,'history'),(6,'tail')]:
            if inputs[j].shape[1]:ans['perm_'+label]=predict(test,(j,slice(None))).cpu().numpy()
    log=dict(epoch=best[1]+1,epochs_run=e+1,tune_loss=best[0],seconds=time.perf_counter()-start,
             parameters=sum(p.numel() for p in net.parameters()),device=str(machine),torch=str(torch.__version__))
    if net.pen is not None:log.update({'penalty_'+str(k):float(v) for k,v in enumerate(F.softplus(net.pen).detach().cpu())})
    return ans,log

def work(folder):
    config=json.loads((folder/'settings.json').read_text())
    torch.set_num_threads(min(6,config['cores']))
    if torch.get_num_interop_threads()!=1:
        try:torch.set_num_interop_threads(1)
        except RuntimeError:pass
    if config['device']=='auto':config['device']='cuda' if torch.cuda.is_available() else 'cpu'
    with np.load(folder/'common.npz',allow_pickle=False) as s:
        sets=[s[k] for k in ('fit','tune','calibrate','test')]
        y,w,c,g,dt=[s[k] for k in ('y','w','c','g','dt')]
    empty=np.empty((len(y),0),np.float32)
    logs=[]
    for a in config['designs']:
        key=a['name']
        with np.load(folder/(key+'.npz'),allow_pickle=False) as d:
            x,img,h,pen=[d[k] for k in ('x','img','h','pen')]
        cfg=[a['widths'],c.shape[1],a['pgs'],img.shape[1],h.shape[1],pen.shape[1]]
        scores,info=train_one((x,c,g if a['pgs'] else empty,img,h,dt,pen),cfg,sets,y,w,dict(config,uniform=a.get('uniform',False)),a['permute'])
        np.savez(folder/(key+'.out.npz'),**scores)
        logs.append(dict(model=key,**info))
    (folder/'done.json').write_text(json.dumps(logs))
if __name__=='__main__':work(Path(sys.argv[1]))
