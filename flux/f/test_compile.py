import os,copy,time,torch
from model import FluxModel
from local_model import enable
from local_runtime import compile_enabled,local_execution
assert os.environ.get('LSB_JOBID') and compile_enabled() and not local_execution()
os.environ['FLUX_COMPILE']='0'; assert not compile_enabled();os.environ['FLUX_COMPILE']='1'
torch.manual_seed(2026);torch.set_num_threads(4)
a=FluxModel({},10,4,{}).cuda();b=enable(copy.deepcopy(a));assert hasattr(b,'_local_rk4_enabled')
assert list(a.state_dict())==list(b.state_dict())
for n in (4,7):
 x=torch.randn(n,4,device='cuda');age=torch.full((n,),55.,device='cuda');elapsed=torch.linspace(0,2,n,device='cuda');obs=torch.randn(n,a.embedding_dim,device='cuda');present=torch.arange(n,device='cuda')%2==0
 def run(m):
  m.zero_grad(set_to_none=True);torch.manual_seed(123)
  state=m.initial_state(x,age,sample=True)
  state=m.advance_state(state,elapsed,sample=True)
  state,raw,balanced=m._observe(state,obs,present,True)
  outputs=(state['h'],state['z'],raw,balanced)
  sum(v.square().mean() for v in outputs).backward()
  return [v.detach() for v in outputs],{k:p.grad.clone() for k,p in m.named_parameters() if p.grad is not None}
 aa,ag=run(a);bb,bg=run(b)
 for u,v in zip(aa,bb):torch.testing.assert_close(u,v,rtol=2e-4,atol=2e-5)
 assert ag.keys()==bg.keys()
 for k in ag:torch.testing.assert_close(ag[k],bg[k],rtol=1e-3,atol=3e-5,msg=k)
 print('PASS compiled forward, stochastic draws, gradients, batch',n,flush=True)
print('PASS HPC compile validation',flush=True)
