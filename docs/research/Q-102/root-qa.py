"""Coordinator's distinct actual MOLA edge, nondivisible interval, opposite rotation."""
from pathlib import Path
import json
from experiment import run
r,_=run(251,'root',thermal=((215.,278.),(284.,204.)),upper=(.41,.2),lower=(.11,.16),velocity=(-3.7,7.1),eps=(.001,-.002),seconds=173,dt=67,omega=-5.4e-5)
for k in ('water','rotatingEnergy','axial','phaseConstituent'):
    assert r['residuals'][k]<1e-12,(k,r['residuals'][k])
Path(__file__).with_suffix('.json').write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n')
print(r['residuals'])
