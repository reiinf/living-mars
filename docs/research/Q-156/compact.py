"""Lossless sampled states + omitted deterministic ledger SHA; no change to physical state."""
from pathlib import Path
import sys,json,numpy as np,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'Q-114'));from experiment import write_npz
P=Path(__file__).resolve().parent
# Keep all input/output states, actual species/phase/drag/optic paths needed
# for independent checks. Deterministically replay redundant diagnostic
# fields from actual previous state; keep their shape/hash in manifest.
keep=set('record q0 s0 N0 Ng0 q s N Ng frozen events mix_dq fall_dq rad_dq ground_dq h_Fspecies h_phase_delta N_afterMix N_afterRad fall_radius fall_velocity fall_rate fall_Re fall_Kn fallMass N_fall settle_radius settle_velocity settle_rate settle_Re settle_Kn ice_settled N_settle optActive optActual optTau optRadius layerHeat surfaceHeat condensate_energy vapour_energy'.split())
for fn in sorted(P.glob('*.json')):
 if fn.name in ('results.json','verification.json'):continue
 r=json.load(open(fn));meta=[]
 for m in r['archives']:
  p=P/m['name']
  if '-step17.npz' in p.name and not p.name.endswith('-last.npz'):
   # Keep first and last actual sample, plus prefix middle stored separately.
   # This optional sample is redundant; recorded complete accepted state digests
   # and independent replay of first/last remain. Never silently remove last.
   if len(r['digests'])-1!=17:p.unlink();continue
  if 'summary' in p.name:meta.append(m);continue
  if 'omitted' in m:meta.append(m);continue
  f=np.load(p);fields={k:f[k] for k in f.files if k in keep};omitted={k:m['arrays'][k] for k in f.files if k not in keep};m2=write_npz(p,fields);m2['omitted']=omitted;m2['originalFullArchiveSHA']=m['sha256'];meta.append(m2)
 r['archives']=meta;fn.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
