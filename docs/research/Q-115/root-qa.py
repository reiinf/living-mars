"""Independent held-out IX age and CO2 proxy sensitivity, non-divisible step."""
from pathlib import Path
from model import run
import json
r,_=run(1,'hetero-fixedT',247.,72.,4.2)
assert r['canonicalStockResidual']<1e-12
assert max(r['maxResidual'])<1e-10
Path(__file__).with_suffix('.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print(r['age'],r['finalWindRMS'],r['maxResidual'])
