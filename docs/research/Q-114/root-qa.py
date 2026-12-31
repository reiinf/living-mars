"""Independent mixed cold surface case, nondivisible steps, opposite rotation."""
from pathlib import Path
from experiment import run
import json
r,_,_=run('root',scenario='cold_surface',seconds=211,dt=79,omega=-6.1e-5,seed=(.14,.33),K=432.1,r=2.7e-6)
assert max(r['maxGlobalResidual'].values())<2e-11
assert r['bankKg']>0 and r['steps']==3
Path(__file__).with_suffix('.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print(r['cells'],r['steps'],r['maxGlobalResidual'],r['flows'].get('ice_settled'))
