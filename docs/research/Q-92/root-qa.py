"""Heldout warm finite saline gas inversions + cold access guard and actual finite source."""
import model as m,numpy as np,json,hashlib
from pathlib import Path
rng=np.random.default_rng(921)
err=[];mass=[];Perr=[]
for j in range(72):
 t=rng.uniform(273.36,298.14);wc=rng.uniform(.08,2.4);S=wc*rng.uniform(.00001,.24);V=rng.uniform(.01,2.);Md=rng.uniform(.02,5);C=rng.uniform(100,30000);A=rng.uniform(.03,2)
 pv=m.warm_aw(t,wc,S)*m.q86.psat(t);v=pv*V/(m.RV*t)
 c=m.q88.Cell(wc,S,C,A)
 E=c.energy(t-m.TM,m.q88.salt.Phases(wc,S,0.,0.,0.,0.))+Md*m.CVD*(t-m.TM)+v*m.q86.uv(t)
 r=m.phase(wc+v,S,E,C,A,V,Md,v,True)
 err.append(abs(r['total_E']-E));mass.append(max(abs(r['liquid_water']-wc),abs(r['vapor']-v)));Perr.append(abs(r['peq_Pa']-pv))
 assert abs(r['T_K']-t)<1e-8
# Supported warm 2x3 contact with finite saline donor, a protected cold transport recipient.
grid=m.q80.q48.Grid.rectangular(np.array([[.32,.16,.03],[.29,.1,0.]]),.26,.31)
src=m.b.Ice(0,.32+1.3,.25,.6,500.,272.,.1)
W=np.full(grid.shape,.45);S=np.full(grid.shape,.0012);T=np.full(grid.shape,286.)
C=np.full(grid.shape,15000.);V=np.full(grid.shape,.6)
r=m.Routing(grid,src,W,S,T,C,V,12000.,.8).simulate([m.b.Power(0,51.,5300.)],270300.,51.,7.,.37)
assert r['max_error']['W_error']<1e-10 and r['max_error']['S_error']<1e-10 and r['max_error']['total_error']<1e-5
out=dict(inversions=len(err),maxEnergyErrorJ=max(err),maxStockErrorKg=max(mass),maxPressureErrorPa=max(Perr),errors=r['max_error'],sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
