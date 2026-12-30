"""Root heldout independent direct state entropy directional differences and
eight common flux ledgers on final nonlinear stable-family sphere."""
from pathlib import Path
import numpy as np,sys,json,importlib.util,hashlib
P=Path(__file__).parent
sp=importlib.util.spec_from_file_location('q47_independent_flux',P/'sphere/core.py');q=importlib.util.module_from_spec(sp);sys.modules[sp.name]=q;sp.loader.exec_module(q)
rng=np.random.default_rng(20261230)
rows=[]
for kind in ('ice','liquid'):
 for level,N in ((1,9),(2,5)):
  m=q.Mesh(level);p=q.Parameters(Tmin=155,Tmax=310)
  for k in range(N):
   n=m.n;x,y,z=m.xyz.T
   u=rng.normal(0,8,(n,3));u-=np.sum(u*m.xyz,axis=1)[:,None]*m.xyz
   T=(220 if kind=='ice' else 287)+4*x+2*y+rng.uniform(-.5,.5,n)
   d=(170 if kind=='ice' else 4300)*(1+.05*z+.01*rng.normal(size=n))
   w=d*rng.uniform(.0005,.003,n) if kind=='ice' else d*rng.uniform(.02,.07,n)
   v=w*rng.uniform(.2,.8,n)
   l=w-v if kind=='liquid' else np.zeros(n)
   a=q.state(d+w,T,w,v,l,m,p,u);r=q.Reconstruction(m,high=bool(k%2),kind=kind)
   rhs,F,_=r.calc(a,p);rate=r.last['actual_entropy_rate'];scale=r.last['entropy_scale']
   # Evaluate actual entropy of two perturbed states, not the analytic gradient.
   # Pair symmetrical relative state step ~1e-4; then halve, Richardson cancel.
   denom=np.maximum(abs(a),np.array([1.,1.,1.,1.,1.,1e-6,1e-6,1e-6]))
   h=1e-4/max(1e-20,np.max(abs(rhs)/denom))
   def SA(s):
    v=q.entropy_area(q.adapter.lift_branch(s,p,kind),p,kind)
    return np.sum(m.area.astype(np.longdouble)*v.astype(np.longdouble),dtype=np.longdouble)
   deriv=lambda t:float((SA(a+t*rhs)-SA(a-t*rhs))/(2*t))
   fd=(4*deriv(h/2)-deriv(h))/3
   # Direct long double scatter, independent actual stored q derivatives.
   book=np.zeros((n,8),dtype=np.longdouble)
   for i,j,f in zip(m.l,m.r,F):book[i]-=f;book[j]+=f
   book/=m.area[:,None]
   dJ=m.radius*(x*rhs[:,2]-y*rhs[:,1])+p.rotation*m.radius**2*(1-z*z)*rhs[:,0]
   exact=np.column_stack((rhs[:,0],rhs[:,4],rhs[:,5],rhs[:,6],dJ,rhs[:,0]-rhs[:,5],rhs[:,5]-rhs[:,6]-rhs[:,7],rhs[:,7]))
   fluxerr=float(np.max(np.max(abs(book-exact),axis=0)/np.maximum(1.,np.max(abs(book),axis=0))))
   norm=float(abs(fd-rate)/max(1.,scale))
   assert fluxerr<5e-12 and rate/scale>-1e-12 and norm<2e-6,(kind,k,fluxerr,norm,rate/scale)
   rows.append(dict(kind=kind,cells=n,high=bool(k%2),directionalEntropyRelative=norm,
     independentEntropyRateNormalized=fd/scale,analyticEntropyRateNormalized=rate/scale,faceLedger=fluxerr))
print(json.dumps(dict(coreSha256=hashlib.sha256((P/'sphere'/'core.py').read_bytes()).hexdigest(),
 cases=len(rows),maxDirectionalEntropyRelative=max(x['directionalEntropyRelative'] for x in rows),
 maxFaceLedger=max(x['faceLedger'] for x in rows),minIndependentEntropyRateNormalized=min(x['independentEntropyRateNormalized'] for x in rows),details=rows),indent=2))
