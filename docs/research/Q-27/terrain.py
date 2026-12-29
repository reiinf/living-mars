"""Offline terrain-only screening. No water, no hydrological flux or climate change.
MESA derived DEM: Mitchell et al. (2026), MIT, CC BY 4.0.
"""
import json, math, sys, heapq, hashlib
from pathlib import Path
import numpy as np
from scipy.ndimage import label
sys.path.append(str(Path(__file__).parent/'deps'))
import rasterio

R=3396190.0
D=((0,1),(1,1),(1,0),(1,-1),(0,-1),(-1,-1),(-1,0),(-1,1))
def solve(z, valid, lat, dx, dy):
    # Latitudes are cell centers and correct for meridian convergence.
    h,w=z.shape
    valid=valid & np.isfinite(z)
    filled=np.full_like(z,np.nan,dtype=float)
    order=np.full(z.shape,-1,dtype=np.int64)
    parent=np.full(z.shape,-1,dtype=np.int64)
    seen=~valid.copy()
    queue=[]
    for y,x in zip(*np.where(valid)):
        # Unknown terrain is an open boundary, never plugged or interpolated.
        if y in (0,h-1) or x in (0,w-1) or any(not valid[y+ddy,x+ddx] for ddy,ddx in D):
            seen[y,x]=True
            filled[y,x]=z[y,x]
            heapq.heappush(queue,(float(z[y,x]),int(y),int(x)))
    popped=[]
    while queue:
        v,y,x=heapq.heappop(queue)
        order[y,x]=len(popped);popped.append((y,x))
        for ddy,ddx in D:
            yy,xx=y+ddy,x+ddx
            if 0<=yy<h and 0<=xx<w and not seen[yy,xx]:
                seen[yy,xx]=True
                u=max(v,float(z[yy,xx]))
                filled[yy,xx]=u
                parent[yy,xx]=y*w+x
                heapq.heappush(queue,(u,yy,xx))
    assert np.all(seen)
    # Exact area for latitude bands on the reference sphere; dx/dy are
    # projected equirectangular distances. No rainfall or discharge assumed.
    area_row=R*dx*(np.sin(np.radians(lat)+dy/(2*R))-np.sin(np.radians(lat)-dy/(2*R)))
    area=np.broadcast_to(area_row[:,None],z.shape)
    acc=np.where(valid,area,0.0).copy()
    route=np.full(z.shape,-1,dtype=np.int64)
    for y,x in popped:
        if parent[y,x]<0:continue
        best=-1.; dest=parent[y,x]
        for ddy,ddx in D:
            yy,xx=y+ddy,x+ddx
            if 0<=yy<h and 0<=xx<w and valid[yy,xx] and filled[yy,xx]<filled[y,x]:
                dist=math.hypot(dy*ddy,dx*ddx*math.cos(math.radians((lat[y]+lat[yy])/2)))
                grade=(filled[y,x]-filled[yy,xx])/dist
                if grade>best: best=grade;dest=yy*w+xx
        route[y,x]=dest
        assert order[dest//w,dest%w]<order[y,x]
    for y,x in reversed(popped):
        dest=route[y,x]
        if dest>=0: acc[dest//w,dest%w]+=acc[y,x]
    outlet=valid&(route<0)
    assert math.isclose(acc[outlet].sum(),area[valid].sum(),rel_tol=1e-12,abs_tol=1e-5)
    depth=filled-z
    assert (depth[valid]>=-1e-9).all()
    return filled,depth,acc,area,route

def aggregate(z,mask,p90,f):
    h,w=z.shape
    shape=(h//f,f,w//f,f)
    out=z.reshape(shape).mean(axis=(1,3))
    valid=(mask==0)&np.isfinite(z)&(z>-9000)&(z<22000)&np.isfinite(p90)&(p90>=0)
    v=valid.reshape(shape).all(axis=(1,3))
    return out,v

def stats(depth,acc,area,valid):
    d=np.where(valid,depth,0)
    comps,n=label((d>=5)&valid,structure=np.ones((3,3)))
    vols=np.bincount(comps.ravel(),weights=(d*area*(comps>0)).ravel())[1:]
    return {'validCells':int(valid.sum()),'areaKm2':float(area[valid].sum()/1e6),
            'depressionAreaAtLeast5mKm2':float(area[(d>=5)&valid].sum()/1e6),
            'depthMaxM':float(d.max()),'geometricCapacityM3':float((d*area).sum()),
            'largest5mComponentPartialCapacityM3':float(max(vols,default=0)),
            'maxContributingAreaKm2':float(acc.max()/1e6),'componentsAtLeast5m':n}

def synthetic_checks():
    n=5;lat=np.zeros(n);valid=np.ones((n,n),bool)
    z=np.full((n,n),10.);z[1:-1,1:-1]=0
    _,d,a,area,_=solve(z,valid,lat,10,10)
    assert np.all(d[1:-1,1:-1]==10) and np.count_nonzero(d)==9
    assert np.isclose((d*area).sum(),9000,rtol=1e-8)
    z=np.broadcast_to(np.arange(n)*5,(n,n)).astype(float).copy()
    _,d,*_=solve(z,valid,lat,10,10); assert np.all(d==0)
    z=np.full((n,n),10.);z[1:-1,1:-1]=0;valid[2,2]=False
    _,d,*_=solve(z,valid,lat,10,10);assert np.nanmax(d)==0
    rng=np.random.default_rng(42)
    for i in range(50):
        size=int(rng.integers(3,25))
        z=rng.integers(-20,100,(size,size)).astype(float)
        valid=rng.random(z.shape)>0.12
        zf,d,a,area,route=solve(z,valid,np.linspace(50,49,size),100,100)
        # independent verification of every edge, no cycles, nonnegative depth
        for y,x in zip(*np.where(valid)):
            seen=set()
            while route[y,x]>=0:
                q=(y,x); assert q not in seen;seen.add(q)
                yy,xx=divmod(int(route[y,x]),size)
                assert valid[yy,xx] and max(abs(y-yy),abs(x-xx))==1 and zf[yy,xx]<=zf[y,x]
                y,x=yy,xx
    return 53

def main():
    root=Path(__file__).parent
    data=json.loads((root/'sources.json').read_text())
    res={'syntheticTests':synthetic_checks(),'description':'Terrain-only geometric screening; no real water predicted. Native source 18m; aggregation excludes any block touching non-predicted or unavailable uncertainty cells. Boundary and unknown terrain treated as open outlets.','sites':{}}
    for name in data['sites']:
        arrays={}
        for k in ('dem','mask','p90'):
            p=root/f'{name}-{k}.tif'
            with rasterio.open(p) as ds:
                a=ds.read(1); tr=ds.transform
                if k=='dem': geo=tr
                else: assert geo.almost_equals(tr,precision=1e-9)
            arrays[k]=a
        z,m,p90=map(arrays.get,('dem','mask','p90'))
        good=(m==0)&np.isfinite(z)&(z>-9000)&(z<22000)&np.isfinite(p90)&(p90>=0)
        site={'center':data['sites'][name],'sourceFiles':{k:{'bytes':(root/f'{name}-{k}.tif').stat().st_size,'sha256':hashlib.sha256((root/f'{name}-{k}.tif').read_bytes()).hexdigest()} for k in arrays},
            'nativePredictedAndUncertaintyPct':float(good.mean()*100),'nativeElevationRangeM':[float(np.min(z[good])),float(np.max(z[good]))],
            'nativeP90QuantilesOfGroupsM':[float(i) for i in np.percentile(p90[good],[10,50,90])],
            'nativeMaskCounts':{str(int(k)):int(v) for k,v in zip(*np.unique(m,return_counts=True))},'cases':{}}
        for f in (4,8,16,32):
            zz,v=aggregate(z,m,p90,f)
            lat=np.degrees((geo.f+(np.arange(zz.shape[0])+0.5)*geo.e*f)/R)
            dx=abs(geo.a)*f;dy=abs(geo.e)*f
            fill,d,a,area,route=solve(zz,v,lat,dx,dy)
            result=stats(d,a,area,v)
            # Stress-test coherent uncalibrated tilts, 20 m end-to-end.
            # Not a statistical interval or inferred MESA error field.
            y=np.linspace(-10,10,zz.shape[0])[:,None]
            x=np.linspace(-10,10,zz.shape[1])[None,:]
            result['tiltStressCapacityM3']={}
            for key,tilt in {'north':y,'south':-y,'east':x,'west':-x}.items():
                _,dd,aa,ar,_=solve(zz+tilt,v,lat,dx,dy)
                result['tiltStressCapacityM3'][key]=stats(dd,aa,ar,v)['geometricCapacityM3']
            site['cases'][str(f*18)]=result
            if f==4:np.savez_compressed(root/f'{name}-72m.npz',z=zz,valid=v,depth=d,contributing=a,route=route,latitude=lat)
        res['sites'][name]=site
    (root/'results.json').write_text(json.dumps(res,indent=2))
    print(json.dumps(res,indent=2))
if __name__=='__main__': main()
