"""Lossless regrouping only of archive file boundaries, each under 800000 bytes."""
from pathlib import Path
import numpy as np,json
P=Path(__file__).resolve().parent
def run(root):
    for mode in ('coarse','refined','fine'):
        p=root/f'{mode}.json'
        if not p.exists():continue
        j=json.load(open(p))
        for row in j:
            old=[root/f for f in row['files']];a=np.concatenate([np.load(x)['rows']for x in old]);new=[]
            for n in range(0,len(a),21000):
                q=root/f'{mode}-stage{row["step"]}-pack{n//21000}.npz';np.savez_compressed(q,rows=a[n:n+21000]);assert q.stat().st_size<800000;new.append(q)
            assert np.array_equal(a,np.concatenate([np.load(x)['rows']for x in new]))
            row['files']=[x.name for x in new]
            for x in old:
                if x not in new:x.unlink()
        p.write_text(json.dumps(j,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run(P)
