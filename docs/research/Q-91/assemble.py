"""Consolidate only actually completed configs, explicitly enumerate missing."""
import model as m,json
from pathlib import Path
P=Path(__file__).parent;D=P.parent
cases=[];missing=[]
for j,cfg in enumerate(m.CONFIGS):
 f=P/f'case-{j:02d}.json'
 if not f.exists():missing.append(dict(case=j,config=cfg));continue
 r=json.loads(f.read_text());r['case']=j;cases.append(r)
inputs=[D/x for x in ('Q-85/model.py','Q-89/model.py','Q-89/results.json','Q-83/model.py','Q-77/model.py','Q-79/sphere/core.py','Q-66/sphere/core.py','Q-45/warm-column/model.py','Q-59/snapshot.json','Q-59/results.json','Q-59/terrain-320.npz','Q-53/mesh-320.npz','Q-11/energy/thermal.mjs','Q-13/energy/opacity.json','Q-13/energy/non-gray.mjs')]
(P/'results.json').write_text(json.dumps(dict(scope='actual bounded Q89/Q83 + Q77 + Q79; no IX',modelSha=m.sha((P/'model.py').read_bytes()),sourceSha={str(x.relative_to(D)):m.sha(x.read_bytes()) for x in inputs},cases=cases,notRun=missing),separators=(',',':'),allow_nan=False))
print('completed',len(cases),'not run',missing)
