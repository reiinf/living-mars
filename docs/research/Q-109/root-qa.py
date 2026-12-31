"""Independent different canonical age and non-divisible step; opposite rotation."""
from pathlib import Path
from model import run
import json
r,_=run(1,9300.,311.,73.,'coupled',-5.7e-5)
for k in ('mass','totalEnergy','layerEnergy','layerJ','inertialEnergy'):
    assert r['maxResidual'][k]<1e-11,(k,r['maxResidual'][k])
assert r['canonicalStockRel']<1e-12
Path(__file__).with_suffix('.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print(r['age'],r['finalWindRMS'],r['maxResidual'])
