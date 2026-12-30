"""Independent actual-RHS and full-step entropy challenge for Q41 flat dry operator."""
import sys,json,math
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).parent/'entropy'))
import entropy_core as e
rng=np.random.default_rng(20270103)
p=e.Parameters();rows=[]
def direct(q,o,p,m,z):
 s0,_,T0,_=e.vars(q,p,z);ss,_,TT,_=e.vars(o,p,z);sd=ss-s0
 cell=sd*(p.cp*np.log(T0/210)-p.R*np.log(s0/(636/3.71)))+ss*(p.cp*np.log1p((TT-T0)/T0)-p.R*np.log1p(sd/s0))
 return math.fsum((m.area*cell).tolist())/(m.area@s0)
for lev,ncase in ((1,40),(2,20),(3,6)):
 m=e.Mesh(lev,3389500.);z=np.zeros(m.n);x=m.xyz;A=m.area;op=e.Operator(m,True)
 for i in range(ncase):
  U=rng.uniform(-35,35);T=rng.uniform(185,230);q=e.equilibrium(m,p,U,T)
  scale=10**rng.uniform(-4,0)
  sig,u,TT,_=e.vars(q,p,z);a=rng.normal(size=3);v=rng.normal(size=3);c=rng.normal(size=3)
  q=e.state(sig*np.exp(scale*.08*(x@a)),TT+scale*8*(x@c),m,p,u+scale*8*(np.cross(v,x)+np.cross(np.cross(c,x),x)))
  row={'cells':m.n,'i':i,'U':U,'T':T,'scale':scale}
  try:
   rhs,_,_=op.calc(q,z,p)
   ss,uu,tt,_=e.vars(q,p,z);mass=A@ss
   grad=np.column_stack((p.cp*np.log(tt/210)-p.R*np.log(ss/(636/3.71))-p.cp-p.R+.5*np.sum(uu*uu,axis=1)/tt,-uu/tt[:,None],1/tt))
   dr=math.fsum((A*np.sum(grad*rhs,axis=1)).tolist())
   row.update(dSdt_per_kg=dr/mass,pair_per_kg=op.last['pair_entropy_rate']/mass,identity_relative=abs(dr-op.last['pair_entropy_rate'])/max(1.,op.last['entropy_scale']),minimum_face_relative=op.last['minimum_face_margin_relative'])
   # full SSPRK2 on independent held-out states, 3600s; no forcings.
   o,r=e.run(q,z,m,p,3600.,high_order=True)
   row.update(deltaS_per_kg=direct(q,o,p,m,z),mass=r['mass_relative'],energy=r['energy_relative_residual'],J=r['axial_characteristic_relative_residual'],retries=r['retries'])
  except (ValueError,RuntimeError) as ex:row.update(rejected=str(ex))
  rows.append(row)
summary={}
for cells in (80,320,1280):
 a=[r for r in rows if r['cells']==cells];ok=[r for r in a if 'rejected' not in r];bad=[r for r in a if 'rejected' in r]
 summary[str(cells)]={'cases':len(a),'accepted':len(ok),'rejected':bad,'negative_semidiscrete':[r for r in ok if r['dSdt_per_kg']<-1e-14],'negative_fullstep':[r for r in ok if r['deltaS_per_kg']<-1e-10], 'min_dSdt':min((r['dSdt_per_kg'] for r in ok),default=None),'min_deltaS':min((r['deltaS_per_kg'] for r in ok),default=None),'max_identity':max((r['identity_relative'] for r in ok),default=None),'max_mEJ':max((max(abs(r['mass']),abs(r['energy']),abs(r['J'])) for r in ok),default=None)}
print(json.dumps({'seed':20270103,'summary':summary},indent=2))
