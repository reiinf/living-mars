"""Keep sampled states and independent ledger inputs, record exact hashes for redundant arrays."""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'Q-114'));from experiment import write_npz
keep=set('record q0 s0 I0 N0 U0 Ng0 q s I N U Ng frozen mix_dq fall_dq rad_dq ground_dq localQ h_F h_phase_delta optActive optTau optDelta representationErrors endR endRe endKnD endMa'.split())
for fn in P.glob('*.json'):
 if fn.name in ('results.json','verification.json'):continue
 r=json.load(open(fn));meta=[]
 if 'archives' not in r:continue
 for m in r['archives']:
  pp=P/m['name']
  if 'summary' in pp.name:meta.append(m);continue
  f=np.load(pp);fields={k:f[k] for k in f.files if k in keep};omit=dict(m.get('omitted',{}));omit.update({k:m['arrays'][k] for k in f.files if k not in keep});m2=write_npz(pp,fields);m2['omitted']=omit;m2['originalFullArchiveSHA']=m.get('originalFullArchiveSHA',m['sha256']) if not m.get('omitted') or m.get('originalFullArchiveSHA') else None;meta.append(m2)
 r['archives']=meta;fn.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
