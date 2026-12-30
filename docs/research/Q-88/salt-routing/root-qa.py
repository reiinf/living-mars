"""Heldout finite salt/water receiver inversions and actual selective runoff."""
from pathlib import Path
import math, json, hashlib
import numpy as np
import model as m
rng=np.random.default_rng(888)
errs=[]; mass=[]; plateau=[]; n=0
for k in range(90):
    W=rng.uniform(.05,3); S=W*rng.uniform(.001,.23); C=rng.uniform(100,30000); A=rng.uniform(.06,3)
    box=m.Cell(W,S,C,A)
    t=rng.uniform(-34,29)
    p=box.assemblage(t); E=box.energy(t,p); q=box.solve(E)
    errs.append(abs(q['E']-E)); mass.append(max(abs(q['liquid_water']+q['ice']+q['hh_water']-W),abs(q['dissolved_salt']+q['halite']+q['hh_salt']-S)))
    assert abs(q['t']-t)<2e-8
    st=box.stem(); lo=st.solid(); hi=st.high(m.TE); e0=box.energy(m.TE,lo);e1=box.energy(m.TE,hi); f=rng.uniform(.05,.95)
    r=box.solve(box.energy(m.TE,lo.blend(hi,f)))
    plateau.append(abs(r['t']-m.TE))
    assert abs(r['liquid_water']-f*hi.liquid_water)<1e-10
    n+=1
# A different 2x3 source with mixed temperatures, initial finite chloride and closed thermal input.
grid=m.q.q48.Grid.rectangular(np.array([[.33,.12,0.],[.25,.04,-.03]]),.27,.33)
src=m.b.Ice(0,float(grid.z[0])+1.5,.4,1.3,800.,270.,.1)
W=np.zeros(grid.shape);W[0,0]=.3
S=W*.12;T=np.array([[280.,260.,249.],[280.,269.,247.]])
C=np.array([[5000.,13000.,23000.],[6500.,1800.,10000.]])
r=m.Routing(grid,src,W,S,T,C).simulate([m.b.Power(0,90,6000)],540000,90,10,1.25)
f=r['fields']; assert abs(f['S'].sum()-S.sum())<1e-12
assert r['max_error']['total_error']<1e-5
assert r['max_error']['W_error']<1e-10 and r['max_error']['S_error']<1e-10
result=dict(inversions=n,plateau=n,maxEnergyErrorJ=max(errs),maxStockErrorKg=max(mass),maxPlateauTErrorK=max(plateau),runoffWaterOutsideKg=float(f['W'].sum()-f['W'][0,0]),runoffSaltOutsideKg=float(f['S'].sum()-f['S'][0,0]),errors=r['max_error'],modelSha=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(result,indent=2,allow_nan=False))
print(json.dumps(result))
