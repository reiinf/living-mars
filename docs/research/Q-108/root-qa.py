"""Independent nondivisible, opposite rotation, different finite bank split."""
from pathlib import Path
from experiment import run
import json
r,_,_=run('root',scenario='contrast',seed=(.17,.43),eps=.0041,seconds=231,dt=83,omega=-6.1e-5)
for k in ('rotatingEnergy','water','dry','axial','phase'):
    assert r['residuals'][k]<2e-11,(k,r['residuals'][k])
Path(__file__).with_suffix('.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print(r['cells'],r['steps'],r['residuals'],r['netPhaseSpeciesKg'])
