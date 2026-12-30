"""Independent finite gross-donor budget oracle on actual Q66 low anchors.
Synthetic high flux stress is NOT physical high dynamics; only tests limiter.
"""
from test import *
rng=np.random.default_rng(20261230);cases=0;maxgross=0.;maxoracle=0.;zeroviol=0;maxbudgeterr=0.;uniform_alpha=0.;waterfill_alpha=0.
for lev,ncase in [(1,40),(2,20)]:
 m=Mesh(lev);rec=Reconstruction(m);x,y,z=m.xyz.T;h=5000*x+1000*y
 for it in range(ncase):
  T=200+8*rng.random(m.n);s=170*(.8+.4*rng.random(m.n));W=.03*rng.random(m.n);W[rng.random(m.n)<.3]=0.;u=(rng.normal(size=(m.n,3))*10);u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz;q=state(s,T,W,W,0,m,p,h,u)
  qt=thermal(q,h,p);dt=base.bound(qt,m,p)*.2;_,low,_=rec.calc(q,p,h)
  # Independent stocks and synthetic extreme high species face demands.
  stock=np.column_stack((q[:,0],q[:,0]-q[:,5],q[:,6],q[:,5]-q[:,6]-q[:,7],q[:,7]));parts=low[:,[5,3,6,7]];scale=np.maximum(stock[m.l,1:],stock[m.r,1:])*np.minimum(m.area[m.l],m.area[m.r])[:,None]/dt
  hi=low.copy();sp=parts+rng.uniform(-3.,3.,parts.shape)*scale
  # Deliberately demand some ice/liquid from globally absent phase; no
  # such demand can be accepted by a finite shared correction.
  if it%3==0:sp[rng.choice(len(sp),4,replace=False),2]=rng.choice([-1.,1.],4)*1e3
  hi[:,[5,3,6,7]]=sp;hi[:,0]=sp.sum(axis=1);hi[:,2]=sp[:,1:].sum(axis=1)
  alpha=donor_limiter(q,low,hi,dt,m,rec);u0=q60.donor_limiter(q,low,hi,dt,m);uniform_alpha+=float(u0.mean());waterfill_alpha+=float(alpha.mean())
  actual=low+alpha[:,None]*(hi-low);F=actual[:,[0,5,3,6,7]];out=np.zeros_like(stock);np.add.at(out,m.l,np.maximum(F,0));np.add.at(out,m.r,np.maximum(-F,0));out*=dt/m.area[:,None]
  zeroviol+=int(np.count_nonzero((stock==0)&(out>0)));gross=np.divide(out,stock,out=np.zeros_like(out),where=stock>0);maxgross=max(maxgross,float(gross.max()));assert not zeroviol and gross.max()<=1-32*np.finfo(float).eps
  f0=low[:,[0,5,3,6,7]];fh=hi[:,[0,5,3,6,7]];el=np.maximum(0,np.maximum(fh,0)-np.maximum(f0,0));er=np.maximum(0,np.maximum(-fh,0)-np.maximum(-f0,0));loout=np.zeros_like(stock);np.add.at(loout,m.l,np.maximum(f0,0));np.add.at(loout,m.r,np.maximum(-f0,0));B=np.maximum(0,(1-64*np.finfo(float).eps)*m.area[:,None]*stock/dt-loout)
  demand=np.zeros((m.n,3,5));refalpha=np.ones(len(F));
  # Build independent adjacency lists rather than production rec.ed.
  for cell in range(m.n):
   edges=np.r_[np.flatnonzero(m.l==cell),np.flatnonzero(m.r==cell)];ee=np.vstack((el[m.l==cell],er[m.r==cell]));assert len(edges)==3
   for j in range(5):
    e=ee[:,j];b=B[cell,j];total=e.sum()
    if total<=b:continue
    # Independent normalized bisection threshold; zero B exact.
    scale=max(float(e.max()),float(b));e=e/scale;b=b/scale;lo0=0.;hi0=float(e.max())
    for _ in range(58):
     mid=(lo0+hi0)/2
     if np.minimum(e,mid).sum()<=b:lo0=mid
     else:hi0=mid
    ratio=np.divide(lo0,e,out=np.ones_like(e),where=e>0);refalpha[edges]=np.minimum(refalpha[edges],np.minimum(1,ratio))
  maxoracle=max(maxoracle,float(np.max(abs(alpha-refalpha))));assert np.max(abs(alpha-refalpha))<1e-10
  use=np.zeros_like(stock);np.add.at(use,m.l,alpha[:,None]*el);np.add.at(use,m.r,alpha[:,None]*er);maxbudgeterr=max(maxbudgeterr,float(np.max(np.maximum(0,use-B)/np.maximum(1,B))));assert np.max(np.maximum(0,use-B)/np.maximum(1,B))<1e-12
  cases+=1
emit(dict(test='synthetic_high_extreme_demand_actual_low_anchor',cases=cases,source_sha=hashlib.sha256(Path(__file__).with_name('core.py').read_bytes()).hexdigest(),max_gross=maxgross,zero_donor_outgoing=zeroviol,max_independent_bisection_alpha_error=maxoracle,max_relative_b_budget_excess=maxbudgeterr,mean_uniform_alpha=uniform_alpha/cases,mean_waterfill_alpha=waterfill_alpha/cases))
