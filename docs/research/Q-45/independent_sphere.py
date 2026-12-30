"""Research-only independent direct entropy derivative and common face ledger.
Heterogeneous heldouts from a seed fixed a priori; exact-zero vapour is invalid
for the finite log gradient and is tested as an explicit rejection.
"""
import numpy as np,sys,json,importlib.util
from pathlib import Path
P=Path(__file__).parent
sp=importlib.util.spec_from_file_location('q45_holdout',P/'sphere/core.py');q=importlib.util.module_from_spec(sp);sys.modules[sp.name]=q;sp.loader.exec_module(q)
rng=np.random.default_rng(20261230);worst=[float("inf"),0.,0.];fail=[];accepted=[]
for level,N in [(1,24),(2,12),(3,3)]:
 m=q.Mesh(level);p=q.Parameters(drag=0)
 for k in range(N):
  n=m.n;x,y,z=m.xyz.T;u=(np.array([8.,-3.,5.])+rng.normal(0,2,(n,3)));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
  T=210+6*x+4*y+rng.uniform(-1,1,n);s=170*(1+.08*z+.02*rng.normal(size=n))
  w=s*rng.uniform(1e-6,1e-3,n);v=w*rng.uniform(.06,1,n)
  if k%4==0:v=w.copy()
  if k%4==1:
   j=rng.random(n)<.3;v[j]=w[j]
  a=q.state(s,T,w,v,m,p,u);r=q.Reconstruction(m,high=True)
  try:
   rhs,F,_=r.calc(a,p)
  except (RuntimeError,ValueError) as e:
   fail.append(dict(cells=n,k=k,reason=str(e)));continue
  # Independent entropy derivative on conserved q, no q45 gradient function;
  # S_A basis from Q43 derivation for frozen species; longdouble reduces
  # cancellation across the huge spherical area.
  d=a[:,0].astype(np.longdouble)-a[:,5];V=a[:,6].astype(np.longdouble);I=a[:,5]-a[:,6]
  ss=a[:,0].astype(np.longdouble);mom=a[:,1:4].astype(np.longdouble)
  U=mom/ss[:,None]
  C=p.cp*d+p.cpv*V+p.ci*I
  Ti=(a[:,4]-.5*ss*np.sum(U*U,axis=1)-p.Lv0*V-p.href*a[:,5])/C
  K=.5*np.sum(U*U,axis=1);L=np.log(Ti/p.tref)-1
  gd=p.cp*L+K/Ti-p.R*(np.log(d)+1);gv=p.cpv*L+(K-p.Lv0-p.href)/Ti-p.Rv*(np.log(V)+1);gi=p.ci*L+(K-p.href)/Ti
  grad=np.column_stack((gd,-U/Ti[:,None],1/Ti,gi-gd,gv-gi))
  terms=grad*rhs*m.area[:,None]
  der=np.sum(terms);scale=max(1.,np.sum(abs(terms)))
  normalized=float(der/scale);err=float(abs(der-r.last['actual_entropy_rate'])/scale)
  # Longdouble face oracle for common mass, E, W,V,J and separate constituents.
  book=np.zeros((n,7),dtype=np.longdouble)
  for l,rr,f in zip(m.l,m.r,F):book[l]-=f;book[rr]+=f
  book/=m.area[:,None]
  c=np.sqrt(1-z*z);east=np.column_stack((-y/c,x/c,np.zeros(n)))
  dJ=(rhs[:,1:4]*east).sum(axis=1)*m.radius*c+p.rotation*m.radius**2*c*c*rhs[:,0]
  exact=np.column_stack((rhs[:,0],rhs[:,4],rhs[:,5],rhs[:,6],dJ-r.j_source,rhs[:,0]-rhs[:,5],rhs[:,5]-rhs[:,6]))
  ferr=float(np.max(np.max(abs(book-exact),axis=0)/np.maximum(1.,np.max(abs(book),axis=0))))
  worst=[min(worst[0],normalized),max(worst[1],err),max(worst[2],ferr)]
  accepted.append(dict(cells=n,k=k,normalizedEntropyDerivative=normalized,independentRateDifference=err,fluxLedger=ferr,coreLocalEntropyIdentity=r.last['entropy_identity_relative']))
# Provable unsupported finite log at mixed-zero vapour: do not infer general positivity.
m=q.Mesh(1);p=q.Parameters();w=np.full(m.n,.00177);v=w.copy();v[0]=0.;s=np.full(m.n,170.);a=q.state(s,210,w,v,m,p)
try:q.Reconstruction(m).calc(a,p)
except RuntimeError as e:zero=str(e)
else:zero='unexpected success'
print(json.dumps(dict(seed=20261230,cases=len(accepted)+len(fail),accepted=len(accepted),failed=fail,minNormalizedEntropyDerivative=worst[0],maxIndependentRateDifference=worst[1],maxFluxLedger=worst[2],zeroVapourControl=zero,details=accepted),indent=2))
assert not fail and len(accepted)==39 and worst[0]>=-1e-12 and max(worst[1:])<1e-12 and zero!='unexpected success'
