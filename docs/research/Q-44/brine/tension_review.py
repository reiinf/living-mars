"""Independent audit of Q44/tension scalar law. No changes to candidate."""
from pathlib import Path
import math,json,sys,importlib.util
from scipy.integrate import quad
from dataclasses import replace
P=Path(__file__).parent
spec=importlib.util.spec_from_file_location('q44_tension_review_target',P.parent/'tension/run.py')
q=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q;spec.loader.exec_module(q)
R=8.31446261815324; gamma=1+R/29
archive=json.loads((P.parent/'tension/results.json').read_text())
maxerr={'x_m3':0.,'event_s':0.,'work_J':0.,'margin_Pa':0.,'mass_kg':0.};checks=0
def check(ok):
 global checks
 checks+=1
 if not ok: raise AssertionError(checks)
def calc(p,x):
 V0=[p.V[i]-p.L0[i] for i in (0,1)]
 vv=[V0[0]+x,V0[1]-x]
 pp=[p.P0[i]*(V0[i]/vv[i])**gamma for i in (0,1)]
 L=[p.L0[0]-x,p.L0[1]+x]
 pc=[2*p.gamma/p.body[i] for i in (0,1)]
 pl=[pp[i]-pc[i] for i in (0,1)]
 # closed-form energy without temperature or mole calculation
 Ugas=[pp[i]*vv[i]*29/R for i in (0,1)]
 Ucap=-sum(pc[i]*L[i] for i in (0,1))
 return pl[0]-pl[1],sum(Ugas)+Ucap,pl,pp,L
for k,v in archive['cases'].items():
 p=q.Params(**v['params']);x=v['terminal']['x_m3']; dp,E,pl,pp,L=calc(p,x)
 E0=calc(p,0)[1];D=E0-E
 err=abs(D-v['heat_J']); maxerr['work_J']=max(maxerr['work_J'],err);check(err<2e-8)
 I=quad(lambda u:calc(p,u)[0],0,x,epsabs=1e-14)[0];check(abs(I-v['heat_J'])<2e-8)
 check(v['heat_J']>=0.)
 check(abs(sum(L)-sum(p.L0))<1e-15)
 check(abs(sum(v['terminal']['water_kg'])-sum(v['initial']['water_kg']))<1e-14)
 if x:
  check(math.copysign(1,x)==math.copysign(1,calc(p,0)[0]))
 for event in v['stop']:
  if event=='existing_vapor_nucleus':
   m=2*p.gamma/p.nucleus_r-(p.Pv-pl[p.nucleus_i]);check(m<=1e-5)
   if v['stop_s']>0:maxerr['margin_Pa']=max(maxerr['margin_Pa'],abs(m));check(abs(m)<1e-5)
  if event=='connected_gas_entry':
   m=2*p.gamma/p.entry_r-(pp[p.entry_i]-pl[p.entry_i]);check(m<=1e-5)
# Independent perturbed mirror with guard index swap, including nonzero event.
for k in ('metastable','vapor_nucleus','gas_entry','both','q42'):
 for r in (130e-6,1e-6):
  p=q.Params(P0=(636.,700.),guard=k,nucleus_r=r)
  a=q.run(p,tmax=3600,max_step=7.5)
  rev=replace(p,P0=p.P0[::-1],V=p.V[::-1],L0=p.L0[::-1],body=p.body[::-1],nucleus_i=1-p.nucleus_i,entry_i=1-p.entry_i)
  b=q.run(rev,tmax=3600,max_step=7.5)
  dx=abs(a['terminal']['x_m3']+b['terminal']['x_m3']);maxerr['x_m3']=max(maxerr['x_m3'],dx);check(dx<1e-13)
  dt=abs(a['stop_s']-b['stop_s']);maxerr['event_s']=max(maxerr['event_s'],dt);check(dt<1e-5)
  check(a['heat_J']>=0 and b['heat_J']>=0)
  check(abs(a['heat_J']-b['heat_J'])<2e-8)
  # Bound labels are tied to signed x, swap these when mirrored
  swap={'positive_transfer_stock_or_void_bound':'negative_transfer_stock_or_void_bound','negative_transfer_stock_or_void_bound':'positive_transfer_stock_or_void_bound'}
  check(sorted(swap.get(x,x) for x in a['stop'])==sorted(b['stop']))
for bad in ({'Pv':float('inf')},{'P0':(636.,)},{'V':(1e-5,1e-5,1e-5)},{'body':(1e-6,)},{'L0':(1e-6,)}):
 try:q.Params(**bad)
 except ValueError:check(True)
 else:check(False)
result={'checks':checks,'maxerr':maxerr}
(P/'tension-review.json').write_text(json.dumps(result,sort_keys=True,indent=2)+'\n');print(result)
