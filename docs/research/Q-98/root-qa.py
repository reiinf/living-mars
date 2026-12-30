"""Heldout finite ice+brine states with known positive ice, independent vapor pressure equality."""
import model as m,numpy as np,json,hashlib
from pathlib import Path
rng=np.random.default_rng(986)
errs=[];ms=[];pr=[]
for j in range(72):
 t=rng.uniform(m.TLOW+.1,m.TUP-.1);S=10**rng.uniform(-7,-1);L=S*(1-m.q88.salt.ice_x(t-m.TM))/m.q88.salt.ice_x(t-m.TM);I=rng.uniform(.02,3.);V=rng.uniform(.01,2.);Md=rng.uniform(.01,5.);C=rng.uniform(200,30000);A=rng.uniform(.05,2.)
 v=m.q86.satmass(t,V);W=L+I+v
 c=m.q88.Cell(L+I,S,C,A)
 E=c.energy(t-m.TM,m.q88.salt.Phases(L,S,I,0.,0.,0.))+Md*m.CVD*(t-m.TM)+v*m.q86.uv(t)
 r=m.phase(W,S,E,C,A,V,Md,v,True)
 assert r['branch']=='cold_ice_brine_equilibrium' and min(r['ice'],r['liquid_water'])>0
 errs.append(abs(r['total_E']-E));ms.append(max(abs(r['liquid_water']-L),abs(r['vapor']-v),abs(r['ice']-I)));pr.append(abs(r['peq_Pa']-m.q86.psat(t)))
 assert abs(r['T_K']-t)<2e-8
out=dict(inversions=len(errs),maxEnergyErrorJ=max(errs),maxStockErrorKg=max(ms),maxPressureErrorPa=max(pr),sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
