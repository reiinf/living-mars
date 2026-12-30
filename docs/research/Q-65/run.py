import json,hashlib
from pack import pack
from model import *
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
cases=[]
# 3h full mesh, reproducible active local operator, no external forcing.
configs=[
 dict(scenario='warm'),dict(scenario='warm',dt=300),
 dict(scenario='warm',terrain=False),dict(scenario='cold'),
 dict(scenario='warm',form='one'),dict(scenario='warm',form='singleT'),
 dict(scenario='warm',wfrac=0),dict(scenario='warm',k=0),
 dict(scenario='warm',seed=True),dict(scenario='warm',seed=True,form='one')]
for cfg in configs:
 r=run(**cfg)
 assert max(r['globalResidualRelative'])<1e-12
 assert max(r['maxLocalAbsoluteResidual'][:2])<1e-9 and r['maxLocalAbsoluteResidual'][2]<1e-3
 cases.append(r)
 print(str(cfg)+' '+str(r['final']),file=sys.stderr,flush=True)
instant_cases=[instant(n,t,terrain) for n in (320,1280) for t in ('cold','warm') for terrain in (False,True)]
# Matched total energy (including elevation offset), dry mass and bank between two/one initial atmosphere.
for i,j in [(0,4),(8,9)]:
 for k in ('initialDryKg','initialWaterKg','initialAbsoluteBookJ'):
  assert math.isclose(cases[i][k],cases[j][k],rel_tol=3e-15,abs_tol=1e-9)
assert cases[6]['initialWaterKg']==cases[6]['final']['surfaceWaterKg']==cases[6]['final']['atmosphereVaporKg']==0
assert cases[7]['final']['atmosphereVaporKg']==0
for r in cases:assert r['final']['unknownSupportWaterKg']==0
result=dict(schema='Q65-spatial-terrain-finite-local-columns-v1',dryR=R,dryMeanColumnKgM2=Dbar,
 inputs={str(p.relative_to(P.parent)):sh(p) for p in (P.parent/'Q-53/mesh-320.npz',P.parent/'Q-53/mesh-1280.npz',P.parent/'Q-59/terrain-320.npz',P.parent/'Q-59/terrain-1280.npz',P.parent/'Q-59/snapshot.json',P.parent/'Q-56/model.py',P.parent/'Q-55/column.py',P.parent/'Q-49/sphere/thermo.py',P.parent/'Q-45/warm-column/model.py',P.parent/'Q-45/thermo/thermo.py')},
 cases=cases,instantControls=instant_cases)
print(json.dumps(pack(result),indent=2,allow_nan=False))
