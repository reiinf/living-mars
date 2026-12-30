"""Compact only after full independent archive verification.
Keep all final raw spatial fields, full nominal warm/cold high event tapes,
first+last nominal Q66 low event samples with actual pre states, and full
regenerable event manifest/QA for omitted dt/splitting/other controls.
"""
from pathlib import Path
import json,hashlib
import numpy as np
import model as m
P=Path(__file__).resolve().parent
R=json.loads((P/'results.json').read_text());V=json.loads((P/'verification.json').read_text());assert R['modelSha']==V['source_sha']==m.sha((P/'model.py').read_bytes()) and len(V['cases'])==len(R['cases'])==12
assert 'archivePolicy' not in R
manifest=dict(scope='all actual full event tapes independently verified before compacting; omitted event arrays regenerate from model.py exact configs',fullResultsSha=m.sha((P/'results.json').read_bytes()),fullVerificationSha=m.sha((P/'verification.json').read_bytes()),cases=[])
remove=[]
for j,c in enumerate(R['cases']):
 orig=c['archives'];manifest['cases'].append(dict(case=j,config=c['config'],archives=orig));c['fullEventCount']=len(c['records']);c['fullEventQA']=V['cases'][j]
 if j in (1,5):c['rawArchiveScope']='full_event_tape';continue
 if j in (0,4):
  with np.load(P/orig[0]['file'],allow_pickle=False) as ff:q=ff['q0'].copy();s=ff['s0'].copy();wall=np.zeros_like(ff['wall'])
  selected=[];ix=0;inds={0,len(c['records'])-1}
  for meta in orig[1:]:
   with np.load(P/meta['file'],allow_pickle=False) as f:
    for k in range(len(f['record'])):
     e={name:f[name][k].copy() for name in f.files}
     if ix in inds:selected.append(dict(**e,q_start=q.copy(),s_start=s.copy(),wall_start=wall.copy(),sample_outer_index=np.asarray(ix,float)))
     q=e['q_dyn'];s=e['s_src'];wall=e['wall_dyn'];ix+=1
  assert ix==c['fullEventCount'] and len(selected)==2
  arr={k:np.stack([v[k] for v in selected],axis=0) for k in selected[0]};sample=m.archive(P/f'case-{j:02d}-sample-first-last.npz',arr);c['archives']=[orig[0],sample];c['rawArchiveScope']='sampled_first_last_events_with_pre_states'
 else:c['archives']=[orig[0]];c['rawArchiveScope']='final_spatial_only_full_tape_verified'
 remove.extend(P/x['file'] for x in orig[1:])
(P/'full-event-manifest.json').write_text(json.dumps(manifest,separators=(',',':'),allow_nan=False))
R['archivePolicy']='compact: all12 final raw spatial; full event tapes cases1,5; sampled first/last case0,4; omitted full tapes verified before deletion'
R['fullEventManifestSha']=m.sha((P/'full-event-manifest.json').read_bytes());R['fullVerificationSha']=m.sha((P/'verification.json').read_bytes());(P/'results.json').write_text(json.dumps(R,separators=(',',':'),allow_nan=False))
keep={P/x['file'] for c in R['cases'] for x in c['archives']};assert all(k.is_file() for k in keep)
for path in remove:assert path not in keep;path.unlink()
for f in P.glob('case-*.json'):f.unlink()
print(dict(retained_npz=len(keep),npz_bytes=sum(f.stat().st_size for f in keep),full_event_files=sum(len(c['archives'])-1 for c in manifest['cases']),deleted_full_event_files=len(remove),manifest_bytes=(P/'full-event-manifest.json').stat().st_size,summary_bytes=(P/'results.json').stat().st_size))
