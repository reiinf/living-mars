"""Small deterministic test entry point, independent of long benchmark logs."""
from run import *
from fct import stage,rk2,scatter
rng=np.random.default_rng(4132026)
api=load(CORE);m=api.Mesh(1,R);geo=Geometry(m)
l,r=m.l,m.r;n=m.n
def flux(mass,cap):
 f=rng.normal(size=len(l));donor=np.where(f>=0,l,r)
 outgoing=np.bincount(donor,weights=abs(f),minlength=n)
 return f*(cap/max(outgoing/mass))
def inv(mass,k=5):
 c=rng.random((k,n));c[rng.random(c.shape)<.3]=0.
 c[-1]+=.3;c/=c.sum(axis=0)
 return c*mass
maxima={k:0. for k in ('mass_error','partition_error','bounds_error','species_permutation_error','uniform_error','min_inventory_negative')}
cases=0
for i in range(100):
 s=np.exp(rng.uniform(-2,5,n));X=inv(s);f1=flux(s,.01+.84*rng.random());s1=s+scatter(n,l,r,f1)
 f2=flux(s1,.01+.84*rng.random());s2=s1+scatter(n,l,r,f2);sf=.5*(s+s2)
 for meth in ('donor','fct','center'):
  out,st1,st2=rk2(s,s1,sf,f1,f2,1.,X,geo,meth)
  c=out/sf;c0=X/s
  masserr=float(np.max(abs(out.sum(axis=1)-X.sum(axis=1))/np.maximum(X.sum(axis=1),1.)))
  part=float(np.max(abs(out.sum(axis=0)-sf)/sf))
  bound=float(np.max(np.maximum(0,np.maximum(c0.min(axis=1)[:,None]-c,c-c0.max(axis=1)[:,None]))))
  perm=rng.permutation(len(X));po,*_=rk2(s,s1,sf,f1,f2,1.,X[perm],geo,meth)
  perr=float(np.max(abs(po-out[perm])/sf))
  uni=np.array([.01,.2,.3,.49,0.])[:,None]*s
  uo,*_=rk2(s,s1,sf,f1,f2,1.,uni,geo,meth)
  ue=float(np.max(abs(uo/sf-uni/s)))
  for k,v in zip(maxima,(masserr,part,bound,perr,ue,max(0.,-out.min()))):maxima[k]=max(maxima[k],v)
  assert max(masserr,part,bound,perr,ue)<1e-10 and out.min()>=0
  assert max(st1.partition_residual,st2.partition_residual,st1.lower_bound_error,st1.upper_bound_error,st2.lower_bound_error,st2.upper_bound_error)<1e-10
  cases+=1
# Deliberate inconsistent actual-stage mass, partition, and sign controls.
s=np.ones(n);X=np.stack((.1*s,.9*s));f=flux(s,.1);end=s+scatter(n,l,r,f)
rejected=[]
for name,ss,tar,ff,xx in [('wrong_target',s,end+.01,f,X),('wrong_partition',s,end,f,X*.99),('negative_pool',s,end,f,np.stack((-.1*s,1.1*s))),('negative_mass',-s,end,f,X)]:
 try:stage(ss,tar,ff,1.,xx,geo,'fct')
 except ValueError:rejected.append(name)
assert len(rejected)==4
# True Q39 accepted stage callback, sharp zero pools and uniform total water.
p=api.Parameters();q=init(api,m,p,20.);z=np.zeros(n);c0=(m.xyz[:,0]>.13).astype(float)
rat=np.stack((.001*c0,.001*(1-c0),np.full(n,.999)))
L=Ledger(m,q[:,0],rat,'fct',geo)
out,info=api.run(q,z,m,p,3600.,on_step=L.callback)
base,_=api.run(q,z,m,p,3600.)
assert np.array_equal(out,base), 'passive callback must not alter dry trajectory'
assert np.max(abs(L.X[:2].sum(axis=0)/L.mass-.001))<1e-10 and L.X.min()>=0
assert L.stats['inventory_relative_residual']<1e-10
print(json.dumps(dict(random_RK2_cases=cases,random_maxima=maxima,rejected_controls=rejected,actual_steps=info['steps'],actual_callback_unchanged_dry=np.array_equal(out,base),actual_callback=L.summary()),indent=2))
