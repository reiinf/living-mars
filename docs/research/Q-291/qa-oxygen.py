import importlib.util,sys,pathlib,math,hashlib,json,numpy as np
from scipy.optimize import brentq
sys.dont_write_bytecode=True
f=pathlib.Path(__file__).resolve().parent.parent/'Q-288'/'surface-grains.py';spec=importlib.util.spec_from_file_location('q291_oxygen',f);q=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q;spec.loader.exec_module(q)
n=0;worst=0.;geomCount=0;doseCount=0;nodes,weights=np.polynomial.legendre.leggauss(6);nodes=(nodes+1)*.5;weights*=.5
def ck(v,m):
 global n
 if not np.all(v):raise AssertionError(m)
 n+=np.size(v)
for rg in [25e-6,50e-6,100e-6,250e-6,500e-6]:
 for e in [0.,.1,.5,1.]:
  for sub,nfilm in [(1,1),(3,4),(5,8)]:
   for ks,D,shell in [(1e-3,math.inf,0.),(1e-6,1e-12,.1)]:
    C=q.Case('audit',rg=rg,exteriorContact=e,ks=ks,Dprod=D,shellFrac=shell);m=q.Model(C,sub,16,nfilm);V,g,ca,T=m.geometry(100.,q.M0,True)
    cap=q.S*C.area*C.depth*(1-shell)**3
    ck(abs(m.cap.sum()-cap)<1e-12,'finite Fe capacity');ck(abs(m.dz.sum()-C.depth)<1e-15,'fixed physical depth')
    expected=(np.arange(round(C.capDepth/(2*rg)))+.5)*2*rg;depths=np.cumsum(m.dz)-m.dz/2
    ck(np.allclose(depths[m.center-m.pi],expected,atol=1e-15,rtol=0),'physical centers invariant')
    Dbulk=q.PHI/q.q279.TAU*C.liquidD*C.liquidK
    ck(math.isclose(float(np.sum(1/g[m.ai:m.center[0]])),rg/(C.area*Dbulk),rel_tol=1e-14),'axial first-grain path resistance')
    if e:
     A=C.area*(1-q.PHI)*e;extent=A*C.exteriorFilm
     ck(abs(V[:m.nf].sum()-extent*C.liquidK)<1e-15,'external finite film volume')
     ck(math.isclose(float(np.sum(1/g[:m.nf])+m.rf[0]),C.exteriorFilm/(A*C.liquidD*C.liquidK),rel_tol=1e-14),'full external film series resistance')
     hemisphere=A/(2*math.pi*rg*rg);expectedCap=hemisphere*q.q279.CAP_PER_KG*q.q279.RHO_SOLID*4*math.pi/3*(rg*(1-shell))**3
     ck(abs(m.cap[0]-expectedCap)<1e-13,'external hemisphere volume drawn once')
    ck(np.sum(m.radialVolume)<=C.area*q.PHI*C.capDepth+1e-15,'radial water subset finite');geomCount+=1
    for frac in [0.,.5,.99]:
     old=m.cap*frac;accessible=V>0
     for c,dt in [(0.,86400.),(1e-6,3600.),(.001,3600.),(1.,86400.)]:
      a,der=m.dose(old,np.full(m.n,c),dt,accessible)
      for j in sorted(set([0,m.center[0],m.center[-1],m.n-1])):
       if m.N[j]==0 or not accessible[j]:ck(a[j]==0,'disconnected or nonreactive');continue
       u0=(1-frac)**(1/3);rstart=m.r0*u0;pref=3*m.cap[j]/(4*math.pi*m.N[j]*m.r0**3)
       def bound(v):return m.cap[j]*(u0**3-(u0*(1-v))**3)
       def dose(v):
        rr=rstart*(1-v*nodes);gap=shell+(1-shell)*(1-u0+u0*v*nodes);integrand=1/ks+(np.zeros_like(rr) if math.isinf(D) else rr*gap/D)
        return pref*rstart*v*float(weights@integrand)+m.rf[j]*bound(v)
       target=c*dt;v=0. if target==0 else 1. if target>=dose(1.) else brentq(lambda z:dose(z)-target,0,1,xtol=5e-15,rtol=1e-14)
       exp=bound(v);err=abs(exp-a[j]);worst=max(worst,float(err));ck(err<=m.cap[j]*1e-9+1e-20,'independent finite physical-radius/film dose');ck(0<=a[j]<=m.cap[j]-old[j]+1e-15,'grain cap');ck(der[j]>=0,'positive derivative')
      doseCount+=1
print(json.dumps({'status':'PASS','checks':n,'geometryCases':geomCount,'doseCases':doseCount,'maxAbsoluteBindingErrorKgM2':worst,'modelSHA':hashlib.sha256(f.read_bytes()).hexdigest(),'scope':'independent geometry/finite resistor and grain dose, not empirical kinetic validation or full trajectory'}))
