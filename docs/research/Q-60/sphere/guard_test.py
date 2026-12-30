"""Adversarial low anchor failure, actual entry-point with synthetic flux.
Synthetic anti-diffusive heat face is deliberately not a physical closure.
It only tests fail-closed behavior, with no mass/energy injection.
"""
from core import *
import json,hashlib
p=Parameters(Tmin=155,Tmax=310);m=Mesh(1);x,y,z=m.xyz.T;q=state(170.,210+10*x,0.,0.,0.,m,p)
T=quantities(q,p)[2];e=int(np.argmax(abs(T[m.l]-T[m.r])));side=np.sign(T[m.r[e]]-T[m.l[e]])
orig=Reconstruction.calc

def bad(self,q,p):
 rhs,F,info=orig(self,q,p);F=F.copy();rhs=rhs.copy();d=np.zeros(len(F));d[e]=side*1e18
 F[:,1]+=d;rhs[:,4]+=m.accumulate(-d,d)/m.area
 return rhs,F,info
Reconstruction.calc=bad
# A 10 microsecond step at the synthetic forcing remains physically
# calorically valid but entropy-negative even at the retry floor.
ledger=[]
try:
 raw,info=run(q,m,p,1e-5,high=False,active=False,entropy_guard=False,on_flux=lambda **r:ledger.append(entropy_delta(r['old'],r['raw'],m.area,p)))
 assert ledger and min(ledger)<-2e-12
 allowed=dict(status='pass',entropy_gain=min(ledger),steps=info['steps'],energy_residual=info['energy_relative_residual'])
except (ValueError,RuntimeError) as e:allowed=dict(status='unexpected fail',reason=str(e));raise
seen=[]
try:
 r,info=run(q,m,p,1e-5,high=False,active=False,entropy_guard=True,on_flux=lambda **r:seen.append(1));raise AssertionError('bad low entropy anchor unexpectedly accepted')
except RuntimeError as err:guarded=dict(status='fail closed',reason=str(err),accepted_callbacks=len(seen));assert not seen
finally:Reconstruction.calc=orig
print(json.dumps(dict(test='synthetic conservative adverse low anchor',source_sha=hashlib.sha256(Path(__file__).with_name('core.py').read_bytes()).hexdigest(),edge=e,heat_transfer_W=float(side*1e18),disabled=allowed,enabled=guarded),indent=2))
