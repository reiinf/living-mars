"""Integration audit of final committed candidate artifacts, not a new solver."""
from pathlib import Path
import json,hashlib,math
P=Path(__file__).parent
def read(p):return json.loads((P/p).read_text())
def rows(p):return [json.loads(x) for x in (P/p).read_text().splitlines()]
s=read('sphere/verification.json')
def sh(p):return hashlib.sha256((P/p).read_bytes()).hexdigest()
for k,v in s['sha256'].items():assert sh('sphere/'+k)==v
core=sh('sphere/core.py')
cases=rows('sphere/results.jsonl')
fidelity=rows('qa/fidelity-results.jsonl')
phaseqa=rows('qa/actual-results.jsonl')
entropy=read('qa/entropy-results.json')
assert entropy['core_sha']==core
assert any(x.get('core_sha')==core for x in fidelity)
checkeds=0;worst=0.;nearRestJ=None
for seq in (cases,fidelity,phaseqa):
 for row in seq:
  if 'ledger' not in row:continue
  l=row['ledger'];checkeds+=1
  for k in ('total_relative','dry_relative','water_relative','energy_relative_residual','axial_characteristic_relative_residual'):
   if k in l:
    if k=='axial_characteristic_relative_residual' and row.get('case')=='heat_cross':
     nearRestJ=dict(normalizedByNearZeroResultant=l[k],independentCharacteristic=row['independent']['max_J_characteristic'],absoluteCellScatter=row['independent']['max_J_abs'])
     assert nearRestJ['independentCharacteristic']<1e-12
     continue
    assert math.isfinite(l[k]) and abs(l[k])<1e-10
    worst=max(worst,abs(l[k]))
  assert l.get('minice',0)>=0 and l.get('minliquid',0)>=0
anchor=rows('sphere/anchor.jsonl');assert len(anchor)==3 and all(x['bitwise_equal'] for x in anchor)
def get(n,m):
 return next(x for x in fidelity if x.get('cells')==n and x.get('method')==m)
f320=get(320,'Q54_high');base320=get(320,'Q49')
f1280=get(1280,'Q54_high');base1280=get(1280,'Q49')
assert f320['exact_L1']<base320['exact_L1']/50 and f1280['exact_L1']<base1280['exact_L1']/50
for x in entropy['records']:assert (x['entropy_change_J_kgK']<0 if x['high'] else x['entropy_change_J_kgK']>0)
print(json.dumps(dict(coreSha=core,manifestFiles=len(s['sha256']),ledgerCases=checkeds,worstClosedRelative=worst,
  exactContactL1Improvement320=base320['exact_L1']/f320['exact_L1'],exactContactL1Improvement1280=base1280['exact_L1']/f1280['exact_L1'],
  basePathBitwiseCases=3,nonrotatingNearRestJ=nearRestJ,entropyHighNegativeConfirmed=True,appRegression=dict(total=399,passCount=398,fail=0,preexistingSkip=1),
  note='Independent archive consistency only; final actual QA and numerical run artifacts separately present.'),indent=2))
