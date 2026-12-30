import hashlib,json
from model import *
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
cases=[]
# 90 days matched control first; seasons extend to full orbital year only for selected cases.
for kw in (
 dict(frac=0,days=90),dict(heat=0,mix=0,days=90),dict(mix=0,days=90),
 dict(days=90),dict(days=90,sub=2),dict(days=90,ground=False),
 dict(days=90,temp='warm',D=11773.247/3.71),
 dict(days=687),dict(days=687,mix=0),
 dict(days=90,level=3,sub=2)):
 r=run(**kw);cases.append(r)
 assert r['maxRelativeMassResidual']<1e-12 and r['maxRelativeEnergyResidual']<1e-12
 assert r['maxExactPhaseResidualJm2']<.1 and r['maxSaturationExcessPa']<.01
assert cases[0]['stockKg']==cases[0]['peakVaporKg']==cases[0]['peakLiquidKg']==0
assert cases[1]['peakRedistributedKg']==0 and cases[2]['peakRedistributedKg']==0
assert cases[3]['peakRedistributedKg']>0
# Manufactured warm equilibrium with finite liquid at triple plateau, separate from GRS scenarios.
D=3173.;W=np.array([500.]);ei,vt=properties(tm,'ice',D,W);el,_=properties(tm,'liquid',D,W)
T,V,I,L=equilibrium(D,W,(ei+el)/2)
assert I[0]>0 and L[0]>0 and abs(I[0]-L[0])<1e-8 and abs(T[0]-tm)<1e-8
plateau=dict(D=D,W=float(W[0]),T=float(T[0]),vapor=float(V[0]),ice=float(I[0]),liquid=float(L[0]),exactEresidual=float(exact_enthalpy(D,T,V,I,L)[0]-(ei+el)[0]/2))
result=dict(plateauControl=plateau,schema='Q56-spatial-conditional-finite-water-bank-v1',radiusM=RADIUS,
 inputs={str(p.relative_to(P.parent)):sh(p) for p in (P/'forcing.json',P.parent/'Q-11/carbon/twolayer.mjs',P.parent/'Q-53/mesh-320.npz',P.parent/'Q-53/mesh-1280.npz',P.parent/'Q-51/model.py',P.parent/'Q-48/planet-water/model.py',P.parent/'Q-45/thermo/thermo.py')},
 cases=cases)
print(json.dumps(result,indent=2,allow_nan=False))
