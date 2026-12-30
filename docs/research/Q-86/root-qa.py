"""Heldout finite phase and atmosphere with heterogeneous access."""
import model as m
import numpy as np,json,hashlib
from pathlib import Path
rng=np.random.default_rng(864)
errs=[]; mass=[]; vres=[]; tested=0
for k in range(84):
 T=rng.uniform(175,305); W=rng.uniform(.04,4); V=rng.uniform(.01,30); C=rng.uniform(100,40000); A=rng.uniform(.1,2.);Md=rng.uniform(.01,40)
 E,v,I,L,h,P,H=m.candidate(T,W,C,A,V,Md,m.G)
 r=m.phase(W,E,C,A,V,Md,v,True)
 t,wv,i,l,hh,pp,th=r
 assert abs(t-T)<1e-8 and min(wv,i,l)>=0 and abs(wv+i+l-W)<1e-12
 errs.append(abs(th+pp-E));mass.append(abs(wv+i+l-W));vres.append(abs(wv-min(W,V*m.psat(t)/(m.RV*t))))
 tested+=1
g=m.q48.Grid.rectangular(np.array([[.4,.15,0.],[.35,.07,-.04]]),.27,.33)
src=m.q74.Ice(0,.4+1.6,.5,1.3,800.,270.,.1)
access=np.array([[True,False,True],[True,True,False]])
V=np.array([[13.,3.,5.],[4.,20.,2.]])
T=np.array([[285.,258.,278.],[280.,269.,247.]])
RH=np.array([[.10,.99,.8],[.2,1.05,.5]])
C=np.array([[5000.,13000.,23000.],[6500.,1800.,10000.]])
s=m.AirRouting(g,src,T,C,V,12000.,RH,access=access)
r=s.simulate([m.q74.Power(0,83.,6000.)],498000.,duration_s=83.,thermal_dt_s=10.,route_dt_s=1.25)
vv=r['vapor'].ravel();assert np.array_equal(vv[~access.ravel()],s._V0[~access.ravel()])
assert r['max_total_residual_J']<1e-5
out=dict(inversions=tested,maxEnergyErrorJ=max(errs),maxWaterErrorKg=max(mass),maxVaporErrorKg=max(vres),sealedVaporBitwise=True,finalVaporKg=float(vv.sum()),initialVaporKg=float(s._V0.sum()),finalIceKg=float(r['ice'].sum()),finalLiquidKg=float(r['liquid'].sum()),maxTotalJ=r['max_total_residual_J'],modelSha=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
