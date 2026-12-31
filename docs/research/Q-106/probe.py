"""Short timing-independent exact-call-count pilot against the actual Q100 cases."""
import cache,json
from pathlib import Path
r=cache.qrun
ref=json.loads((cache.Q100/'results.json').read_text())['cases']
for name in ('thermal_base_adaptive','air_base_adaptive','thermal_finegrid_adaptive','air_finegrid_adaptive'):
    v=ref[name]
    with cache.exact_memo() as memo:
        m,f,out=r.case(v['dx'],v['factor'],v['cut'],v['mode'],v['dt'],v['adaptive'],v['threshold'],v['adapt_dt'],retain_raw=False)
    assert out['field_sha']==v['field_sha']
    print(name,memo.stats(),flush=True)
