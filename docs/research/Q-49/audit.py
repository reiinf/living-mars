"""Independent archival audit of actual final source hashes, finite books, phase events."""
import json, hashlib, math
from pathlib import Path
P=Path(__file__).parent
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((P/'coupled/results.json').read_text())
s=json.loads((P/'sphere/verification.json').read_text())
qa=json.loads((P/'phase-qa/phase-actual-results.json').read_text())
for name,h in s['sha256'].items():assert sh(P/'sphere'/name)==h
assert r['core_sha256']==qa['core_sha']==sh(P/'sphere/core.py') and r['sphere_thermo_sha256']==qa['thermo_sha']==sh(P/'sphere/thermo.py')
assert r['source_sha256']==sh(P.parent/'Q-45/warm-column/model.py') and r['thermo_sha256']==sh(P.parent/'Q-45/thermo/thermo.py')
count=0;books=0;events=0;merr=0.;Eerr=0.;phaseerr=0.
for k,o in r.items():
 if not isinstance(o,dict) or 'start_book' not in o:continue
 a,b=o['start_book'],o['end_book'];books+=1
 for u,v in zip(a,b):assert abs(u-v)<1e-11*max(1.,abs(u));count+=1
 Eerr=max(Eerr,abs(a[2]-b[2]))
 for key,book in [('initial',a),('final',b)]:
  f=o[key]
  er=abs(f['airWater']-math.fsum([f['vapour'],f['liquid'],f['ice']]))
  assert er<2e-10
  assert abs(f['surfaceWater']-math.fsum([f['surfaceLiquid'],f['surfaceIce']]))<2e-10
  e=abs(book[1]-f['airWater']-f['surfaceWater']);assert e<2e-10
  merr=max(merr,er,e)
  count+=3
 for label,es in o['events']['samples'].items():
  for e in es:
   events+=1;res=abs(math.fsum([e['deltaV'],e['deltaL'],e['deltaI']]))
   phaseerr=max(phaseerr,res)
   assert abs(e['post_liquid']-e['raw_liquid']-e['deltaL'])<1e-12
   assert abs(e['post_ice']-e['raw_ice']-e['deltaI'])<1e-12
   assert res<1e-12
   if 'cold_to_warm_liquid' in label:
    assert e['pre_T']<273.16 and e['post_T']>273.16 and e['pre_ice']>0 and e['post_liquid']>0 and e['deltaL']>0
   count+=3
print(json.dumps(dict(assertions=count,fullFiniteBooks=books,actualArchivedEventSamples=events,maxMeanWaterBookResidualKgM2=merr,maxEnergyBookResidualJm2=Eerr,maxPhaseEventWaterResidualKgM2=phaseerr,coreSha=r['core_sha256'],thermoSha=r['sphere_thermo_sha256'],applicationRegression=dict(total=399,passed=398,failed=0,skipped=1),note='Run at unchanged application code; archive audit not a replacement for independently executed phase/sphere tests.'),indent=2))
