"""Read actual rejected candidate without advancing state; preserve original guard."""
from pathlib import Path
import json,numpy as np
import extended as K
P=Path(__file__).resolve().parent;m,z,*_=K.C.q101.inputs();out={}
for name in ('heldfastresume','heldslowresume'):
 path=P/(name+'.json')
 if not path.exists():continue
 r=json.load(open(path));f=np.load(P/(name+'-summary.npz'));failure=r['failure']
 if not failure:continue
 # Capture exactly the state where independent Q144 guard trips, without
 # ever returning it as accepted. Q155 actual solve still executes first.
 orig=K.check_radii;actual=K.base.__globals__['check_radii'];obs=[]
 def inspect_guard(q,N,z,broadband):
  d=K.K.K.radii(q,N,z)
  bad=(d['ice']>0)&((d['radius']<.8e-6)|(d['radius']>100e-6)|(d['T']<160)|(d['T']>270))
  for i,j in np.argwhere(bad):
   v=d['velocity'][i,j];T=d['T'][i,j];obs.append(dict(cell=int(i),layer=int(j),radiusM=float(d['radius'][i,j]),temperatureK=float(T),pressurePa=float(d['pressure'][i,j]),iceKgM2=float(d['ice'][i,j]),activeNPerM2=float(N[i,j,2]),Re=float(d['Re'][i,j]),KnD=float(d['Kn'][i,j]/2),Mach=float(v/np.sqrt(K.D155.GAMMA*K.D155.RCO2*T))))
  return orig(q,N,z,broadband)
 # Both source-derived end and original heat path refer to guard; keep originals.
 K.base.__globals__['check_radii']=inspect_guard;K.check_radii=inspect_guard;args=[f[k].copy() for k in ('q','s','N','Ng')];old=[x.copy() for x in args]
 try:K.run_step(*args,z,m,failure['record'],K.C.OMEGA,alpha=r['alpha'],broadband=True)
 except (ValueError,RuntimeError,ArithmeticError) as e:assert str(e)==failure['message'] and type(e).__name__==failure['type'];assert all(np.array_equal(a,b) for a,b in zip(args,old));out[name]=dict(failure=failure,opticalCandidates=obs,inputUnchanged=True)
 else:raise AssertionError('guard unexpectedly accepted')
 finally:K.base.__globals__['check_radii']=actual;K.check_radii=orig
(P/'rejected-candidates.txt').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2),flush=True)
