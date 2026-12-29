"""Independent threshold-connectivity oracle and existing MOLA registration check."""
import json, math, hashlib
from collections import deque
from pathlib import Path
import numpy as np
from terrain import solve, rasterio, R
root=Path(__file__).parent
def oracle(z,valid):
    h,w=z.shape
    out=np.full(z.shape,np.nan)
    neighbors=[(y,x) for y in (-1,0,1) for x in (-1,0,1) if (y,x)!=(0,0)]
    # For each possible level, exhaustively trace all valid cells at/below level
    # connected to boundary or unknown, independent of priority-queue solver.
    for level in sorted(np.unique(z[valid])):
        allowed=valid&(z<=level)
        seen=set();q=deque()
        for y,x in zip(*np.where(allowed)):
            if y in (0,h-1) or x in (0,w-1) or any(not valid[y+dy,x+dx] for dy,dx in neighbors):
                q.append((y,x));seen.add((y,x))
        while q:
            y,x=q.popleft()
            if np.isnan(out[y,x]):out[y,x]=level
            for dy,dx in neighbors:
                yy,xx=y+dy,x+dx
                if 0<=yy<h and 0<=xx<w and allowed[yy,xx] and (yy,xx) not in seen:
                    seen.add((yy,xx));q.append((yy,xx))
    return out

rng=np.random.default_rng(20261229);count=0;cells=0
for i in range(100):
    h,w=rng.integers(3,14,2)
    z=rng.integers(-8,9,(h,w)).astype(float); valid=rng.random(z.shape)>0.15
    a,*_=solve(z,valid,np.linspace(-2,2,h),72,72)
    b=oracle(z,valid)
    assert np.array_equal(a,b,equal_nan=True)
    count+=1;cells+=valid.sum()
print('Independent flood oracle:',count,'grids;',cells,'cells exactly matched')
res=json.loads((root/'results.json').read_text())
res['independentThresholdOracle']={'grids':count,'validCells':int(cells),'maxAbsoluteErrorM':0}
manifest=json.loads((root/'manifest.json').read_text())
for name,s in res['sites'].items():
    site=next(d for d in manifest['sites'] if d['id']==name)
    bounds=site['bounds'];n=site['gridSize'];p=root/f'{name}-mola.bin';raw=p.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==site['files'][p.name]['sha256']
    mola=np.frombuffer(raw,dtype='<i2').reshape(n,n)
    # Match centers on geographic grid; compare co-located MESA local block
    # averages to the existing MOLA grid, not a fully independent validation.
    lon=bounds['west']+(np.arange(n)+.5)*(bounds['east']-bounds['west'])/n
    lat=bounds['north']-(np.arange(n)+.5)*(bounds['north']-bounds['south'])/n
    with rasterio.open(root/f'{name}-dem.tif') as ds:
        z=ds.read(1); tr=ds.transform
        xs=R*np.radians(lon); ys=R*np.radians(lat)
        X=(xs-tr.c)/tr.a;Y=(ys-tr.f)/tr.e
        halfx=abs(R*np.radians((bounds['east']-bounds['west'])/n)/tr.a)/2
        halfy=abs(R*np.radians((bounds['north']-bounds['south'])/n)/tr.e)/2
        pairs=[]
        for i in np.where((Y>=halfy)&(Y<=z.shape[0]-halfy))[0]:
          for j in np.where((X>=halfx)&(X<=z.shape[1]-halfx))[0]:
            y0,y1=math.ceil(Y[i]-halfy-.5),math.ceil(Y[i]+halfy-.5)
            x0,x1=math.ceil(X[j]-halfx-.5),math.ceil(X[j]+halfx-.5)
            tile=z[y0:y1,x0:x1]
            assert tile.size and np.isfinite(tile).all()
            pairs.append((float(mola[i,j]),float(tile.mean())))
    a,b=np.array(pairs).T
    diff=b-a
    s['existingMolaComparison']={'coLocatedCells':len(pairs),'meanDeltaM':float(diff.mean()),'meanAbsoluteDeltaM':float(np.abs(diff).mean()),'rmseM':float(np.sqrt(np.mean(diff**2))),'correlation':float(np.corrcoef(a,b)[0,1]),'note':'MESA is aligned to MOLA; this is a registration/coarse-scale consistency check, not independent elevation truth.'}
    print(name,s['existingMolaComparison'])
(root/'results.json').write_text(json.dumps(res,indent=2))
