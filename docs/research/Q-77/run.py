import json,hashlib,os
from model import *
from pack import pack
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
configs=[
 dict(),dict(dt=150),dict(dynamics=False),dict(k=0.),dict(wfrac=0.),
 dict(scenario='cold_contact'),dict(scenario='cold_contact',dt=150),dict(scenario='cold_contact',dynamics=False),dict(scenario='cold_contact',settle=0.)]
cases=[]
ckdir=Path(os.environ['Q77_CHECKPOINT_DIR']) if os.environ.get('Q77_CHECKPOINT_DIR') else None
if ckdir:ckdir.mkdir(exist_ok=True)
for j,cfg in enumerate(configs):
 cpfile=ckdir/f'case{j}.json' if ckdir else None
 if cpfile and cpfile.exists():
  ck=json.loads(cpfile.read_text());assert ck['config']==cfg;r=ck['result']
 else:
  r=run(**cfg)
  if cpfile:
   tmp=cpfile.with_suffix('.tmp');tmp.write_text(json.dumps(dict(config=cfg,result=r),allow_nan=False));tmp.replace(cpfile)
 assert max(r['maxGlobalResidualRelative'])<1e-11
 assert r['terrainTorqueResidualToTotalJ']<1e-11
 cases.append(r);print(cfg,r['final'],file=sys.stderr,flush=True)
assert cases[0]['final']['maxWind']>1e-6 and cases[2]['final']['maxWind']==0
assert cases[3]['final']['atmosWaterKg']==cases[4]['final']['atmosWaterKg']==0
assert cases[4]['final']['surfaceWaterKg']==0
result=dict(schema='Q77-actual-Q66-Q45-surface-moist-terrain-v1',radiusM=RADIUS,dryR=p.R,cp=p.cp,rotation=p.rotation,gravity=p.g,CS=CS,CD=CD,
 inputs={str(p.relative_to(P.parent)):sh(p) for p in (P.parent/'Q-53/mesh-320.npz',P.parent/'Q-59/terrain-320.npz',P.parent/'Q-59/results.json',P.parent/'Q-66/sphere/core.py',P.parent/'Q-60/sphere/core.py',P.parent/'Q-49/sphere/thermo.py',P.parent/'Q-45/thermo/thermo.py',P.parent/'Q-45/warm-column/model.py',P.parent/'Q-43/coupled/model.py')},
 cases=cases)
print(json.dumps(pack(result),indent=2,allow_nan=False))
