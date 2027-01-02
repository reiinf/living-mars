"""Independent Q279 shrinking-grain exposure oracle with quadrature, no use of solver's cubic polynomial.
Does not establish mineral-specific reaction rates. Selected physical geometry cases only.
"""
import numpy as np, math,json,hashlib,sys,importlib.util
from pathlib import Path
from scipy.optimize import brentq
P=Path(__file__).resolve().parent
f=P.parent/'Q-279/pore-grains.py'
sys.dont_write_bytecode=True
spec=importlib.util.spec_from_file_location('q284_oxygen',f);q=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q;spec.loader.exec_module(q)
count=0;worst=0.; cases=0
nodes,weights=np.polynomial.legendre.leggauss(6); nodes=(nodes+1)*.5;weights*=.5
def check(v,m):
 global count
 if not np.all(v):raise AssertionError(m)
 count+=np.size(v)
for grain in [25e-6,100e-6,500e-6]:
 for shell in [0.,.01,.1]:
  for ks,D in [(1e-9,1e-18),(1e-6,1e-12),(1e-3,math.inf)]:
   col=q.Column(q.Case('audit',radius_grain=grain,ks=ks,Dprod=D,init_shell=shell),8)
   for gasf,liqf in [(1,0),(.2,0),(0,1)]:
    gas=np.full(8,gasf);liq=np.full(8,liqf); contact=gasf+liqf
    for frac in [0,.5,.99]:
     old=col.cap*frac
     for c,h in [(0.,86400.),(1e-6,3600.),(.001,3600.),(1.,86400.)]:
      a,deriv=col.advance_grains(old,np.full(8,c),h,gas,liq)
      for j in [0,7]:
       # Independent physical radius integrand, not Q279's factored cubic.
       # Convert ds->physical radius, dB/dr= -3 capacity r^2/r0^3.
       u0=(1-frac)**(1/3);rstart=col.r0*u0
       pref=3*col.cap[j]/(4*math.pi*col.grains[j]*contact*col.r0**3)
       def dose(v):
        # v = consumed radial fraction of the CURRENT core; integrate from new radius.
        # Normalize the quadrature interval to avoid cancellation/roundoff warnings
        # for radii separated by less than a few physical ulps.
        # Fixed Gauss--Legendre rule is exact for this quadratic radius integrand.
        r=rstart*(1-v*nodes)
        gap=shell+(1-shell)*(1-u0+u0*v*nodes)
        integrand=1/ks+(np.zeros_like(r) if math.isinf(D) else r*gap/D)
        val=rstart*v*float(weights@integrand)
        return pref*val
       target=h*c
       if target==0:v=0.
       elif target>=dose(1.):v=1.
       else:v=brentq(lambda z:dose(z)-target,0,1,xtol=5e-15,rtol=1e-14)
       expected=col.cap[j]*(u0**3-(u0*(1-v))**3)
       err=abs(expected-a[j]);worst=max(worst,float(err))
       check(err<=col.cap[j]*1e-10+1e-20,'quadrature vs finite grain')
       check(0<=a[j]<=col.cap[j]-old[j]+1e-15,'bounded')
       check(deriv[j]>=0,'nonnegative derivative')
      cases+=1
# Finite resistance conductance against hand-computed two-cell flux coefficient and molecular limits.
for r in [1e-7,1e-5,1e-4]:
 for day in [0,100,178]:
  c=q.Case('audit',radius_pore=r);z=q.Column(c,8)
  vol,g,ca,gas,liq,Pp,T=z.coeff(day,q.M0,False)
  D=q.dry_D(T,Pp,r);check(D>0 and D<=q.fuller(T,Pp) and D<=q.knudsen(T,r),'Bosanquet limit')
  check(abs(g[0]-2*c.fraction*c.obstruction*D/z.dz[0])<1e-12,'boundary face')
  check(np.allclose(g[1:-1],2*c.fraction*c.obstruction*D/(z.dz[:-1]+z.dz[1:]),rtol=1e-14,atol=1e-15),'inner face series')
  check(g[-1]==0,'impermeable bottom')
output={'status':'PASS','checks':count,'quadratureCases':cases,'maxAbsoluteBindingErrorKgM2':worst,'modelSHA':hashlib.sha256(f.read_bytes()).hexdigest(),'scope':'independent quadrature and resistance checks; no empirical kinetic validation or full trajectory claim'}
(P/'oxygen-results.json').write_text(json.dumps(output,indent=2)+'\n');print(output)
