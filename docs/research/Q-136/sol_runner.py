"""Independent duration extension, same cloud-seeded bank and bounded Q126 retry."""
from pathlib import Path
import json
import run as r
P=Path(__file__).resolve().parent
name='seeded_cloud_sol';cand=r.trajectory(name,'cold_seed',r.m.q101.q83.SOL,200.,candidate=True,cache=False,adaptive=True,checkpoint=True);o=cand[0];o['priorArchiveExact']=None;o['baselineAllFullDigestsMatch']=None
report=dict(case=o,archive=r.save(name,cand,keep='last'))
(P/'sol-results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
for suffix in ('.checkpoint.npz','.checkpoint.json'):(P/(name+suffix)).unlink(missing_ok=True)
print('SOL',o['seconds'],o['status'],o['failure'],o['stepCPUSeconds'],flush=True)
