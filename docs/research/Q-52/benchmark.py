"""Same-machine, same exact initial Valles/Hellas state: Q48 full/pruned."""
from model import *
import hashlib,json
results={}
for site in ('valles','hellas'):
    with np.load(HERE/(site+'-reference.npz')) as x:
        g=q48.Grid(x['z'],x['area'],x['dx'],float(x['dy']))
        v=x['initial'];m=x['mask']
    g2,info=prune(g,v);a=q48.evolve(g,v,duration_s=3600.,dt_s=7.5,record=6,mask=m);b=q48.evolve(g2,v,duration_s=3600.,dt_s=7.5,record=6,mask=m)
    assert np.array_equal(a['final'],b['final'])
    results[site]=dict(full_seconds=a['seconds'],pruned_seconds=b['seconds'],speedup=a['seconds']/b['seconds'],identical_float64=True,faces=info,state_sha256=hashlib.sha256(a['final'].astype('<f8').tobytes()).hexdigest())
(HERE/'benchmark.json').write_text(json.dumps(results,indent=2,sort_keys=True)+'\n');print(results)
