import json,hashlib,os
from model import *
from pack import pack
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
cases=[]
ids=select(1280)
configs=[
 dict(scenario='warm',archived=0,seconds=1800),dict(scenario='warm',terrain=False,archived=2,seconds=1800),dict(scenario='cold',archived=3,seconds=1800),
 dict(scenario='warm',seed_cold=True,seconds=1800),
 # Cheap actual Q55 paired baseline, same initial colder-seed H and stocks as case 3.
 dict(scenario='warm',seed_cold=True,seconds=1800,legacy=True),
 # Heldout actual 1280 geography, not a population-wide estimate.
 dict(n=1280,seed_cold=True,seconds=1800,only=ids),
 dict(n=1280,seed_cold=True,seconds=1800,dt=300,only=ids),
 dict(n=1280,seed_cold=True,seconds=1800,only=ids,legacy=True),
 dict(n=1280,scenario='warm',seconds=1800,only=ids,wfrac=0.),
 dict(scenario='warm',archived=0,seconds=1800,legacy=True)]
ckdir=Path(os.environ['Q67_CHECKPOINT_DIR']) if os.environ.get('Q67_CHECKPOINT_DIR') else None
if ckdir:ckdir.mkdir(exist_ok=True)
for k,cfg in enumerate(configs):
 cpfile=ckdir/f'case{k}.json' if ckdir else None
 if cpfile and cpfile.exists():
  ck=json.loads(cpfile.read_text());assert ck['config']==cfg;r=ck['result']
 else:
  r=run(**cfg)
  if cpfile:
   tmp=cpfile.with_suffix('.tmp');tmp.write_text(json.dumps(dict(config=cfg,result=r),allow_nan=False));tmp.replace(cpfile)
 cases.append(r)
 print(str({k:v for k,v in cfg.items() if k!='only'})+' '+str(r['final']),file=sys.stderr,flush=True)
for i,j in [(3,4),(5,6),(5,7),(0,9)]:
 for k in ('initialDryKg','initialWaterKg','initialPhysicalBookJ'):
  assert math.isclose(cases[i][k],cases[j][k],rel_tol=2e-15,abs_tol=1e-8)
assert cases[8]['initialWaterKg']==cases[8]['final']['vaporKg']==cases[8]['final']['iceKg']==0
assert cases[3]['flows']['ice_fall']>0 and cases[4]['flows']['fall_gpe']>0
result=dict(schema='Q67-real-terrain-column-hydrostatic-book-v1',dryR=p.R,dryMeanColumnKgM2=q65.Dbar,pulse=pulse_control(),heldoutIndices=ids,
 inputs={str(p.relative_to(P.parent)):sh(p) for p in (P.parent/'Q-53/mesh-320.npz',P.parent/'Q-53/mesh-1280.npz',P.parent/'Q-59/terrain-320.npz',P.parent/'Q-59/terrain-1280.npz',P.parent/'Q-59/snapshot.json',P.parent/'Q-65/model.py',P.parent/'Q-65/results.json',P.parent/'Q-65/spatial.npz',P.parent/'Q-62/column.py',P.parent/'Q-55/column.py',P.parent/'Q-45/warm-column/model.py',P.parent/'Q-49/sphere/thermo.py',P.parent/'Q-45/thermo/thermo.py')},
 cases=cases)
print(json.dumps(pack(result),indent=2,allow_nan=False))
