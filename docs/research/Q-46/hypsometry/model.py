"""Coarse genuine repo MOLA hypsometry. Geometry only; NO global water stock assigned.
Uniform water-level thought experiment, not an accessible/resolved Martian ocean.
"""
from pathlib import Path
import numpy as np,math,json,hashlib,time
from collections import deque
P=Path(__file__).resolve().parents[4]
# repo-relative input same as src/elevation.js: 720x360 uint8, -10000+125*q metres.
G=P/'assets/mola-height.bin'
W,H=720,360;R=3396190.;LO=-10000.;STEP=125.
def load():
    b=G.read_bytes()
    if len(b)!=W*H:raise ValueError('MOLA grid byte length')
    z=np.frombuffer(b,dtype=np.uint8).reshape(H,W)
    # exact simple spherical cell areas, not cos(center) approximation.
    phi=np.linspace(np.pi/2,-np.pi/2,H+1)
    area=(2*np.pi/W)*R**2*(np.sin(phi[:-1])-np.sin(phi[1:]))
    return b, z, area
def pieces(z,area):
    a=np.bincount(z.ravel(),weights=np.repeat(area,W),minlength=256)
    el=LO+STEP*np.arange(256)
    return el,a
def at(level,el,a):
    h=np.maximum(0,level-el)
    return float(a@h),float(a[el<level].sum())
def inverse(V,el,a):
    if not math.isfinite(V) or V<0:raise ValueError('volume')
    nz=np.flatnonzero(a)
    if not len(nz):raise ValueError('grid')
    if not V:return float(el[nz[0]])
    accumA=0.;accumAz=0.
    for i in nz:
        if accumA:
            capacity=accumA*el[i]-accumAz
            if V<=capacity:return float((V+accumAz)/accumA)
        accumA+=a[i];accumAz+=a[i]*el[i]
    return float((V+accumAz)/accumA)
def connected(z,area,level,diagonal=False):
    """Finite four/eight-neighbor wet cells. Periodic longitude, no artificial
    connection through a pole point or across north/south. This is cell
    adjacency, not continuous terrain inundation."""
    dep=np.maximum(0.,level-(LO+STEP*z.astype(float)))
    wet=dep>0;seen=np.zeros(z.shape,bool);rows=[]
    off=[(-1,0),(1,0),(0,-1),(0,1)]
    if diagonal:off.extend([(-1,-1),(-1,1),(1,-1),(1,1)])
    for y,x in zip(*np.where(wet)):
        if seen[y,x]:continue
        queue=deque([(int(y),int(x))]);seen[y,x]=True;n=0;A=V=0.
        while queue:
            i,j=queue.popleft();n+=1;A+=area[i];V+=area[i]*dep[i,j]
            for dy,dx in off:
                k=i+dy;l=(j+dx)%z.shape[1]
                if 0<=k<z.shape[0] and wet[k,l] and not seen[k,l]:
                    seen[k,l]=True;queue.append((k,l))
        rows.append((V,A,n))
    return sorted(rows,reverse=True)
def main():
    start=time.perf_counter();raw,z,area=load();el,a=pieces(z,area);A=4*np.pi*R**2
    assert abs(a.sum()/A-1)<2e-13
    out=[]
    for depth in (.001,.01,.1,1,10,100,1000):
        V=A*depth
        level=inverse(V,el,a);val,wet=at(level,el,a)
        direct=float(np.sum(np.maximum(0.,level-(LO+STEP*z.astype(float)))*area[:,None]))
        components4=connected(z,area,level);components8=connected(z,area,level,True)
        cf=lambda c:dict(count=len(c),largestVolumeFraction=c[0][0]/V if c else 0.,largestCells=c[0][2] if c else 0,volumeResidualRelative=(sum(x[0] for x in c)-V)/V)
        assert abs(val-V)/V<1e-7 and abs(direct-V)/V<1e-7
        out.append(dict(hypotheticalGlobalEquivalentDepthM=depth,waterVolumeM3=V,levelM=level,wetAreaFraction=wet/A,
          directVolumeRelError=(direct-V)/V,areaHistogramVolumeRelError=(val-V)/V,adjacency4=cf(components4),adjacency8=cf(components8)))
    # Uniform level profiles are spatially disconnected static geometry.
    rows=[]
    for level in range(-8000,4001,500):
        V,wet=at(level,el,a);rows.append(dict(levelM=level,wetAreaFraction=wet/A,volumeM3=V,equivalentDepthM=V/A,
             volumeQuantizationOnlyBoundsM3=[at(level-62.5,el,a)[0],at(level+62.5,el,a)[0]]))
    # independent simple closed form and random small-array integration oracles.
    rng=np.random.default_rng(20261230);maxerr=0.
    for _ in range(120):
        elev=np.arange(20)*125-1000.;a0=rng.uniform(1,100,20);v=rng.uniform(.01,10000)
        L=inverse(v,elev,a0);actual=sum(float(w)*max(0,L-float(h)) for h,w in zip(elev,a0));maxerr=max(maxerr,abs(actual-v)/v)
    assert maxerr<1e-8
    print(json.dumps(dict(scope='coarse MOLA geometric sensitivity only, no current IX global water volume known',inputSha256=hashlib.sha256(raw).hexdigest(),
      width=W,height=H,cellDegrees=.5,heightQuantizationM=125,radiusM=R,sphereAreaM2=A,minEncodedM=float(el[np.flatnonzero(a)[0]]),
      maxEncodedM=float(el[np.flatnonzero(a)[-1]]),hypothetical=out,levelGeometry=rows,
      oracles=dict(inverseRandom120MaxRelative=maxerr,areaRelativeError=(a.sum()-A)/A,compactHistogramBytes=256*8,sourceGridBytes=len(raw))),indent=2))
if __name__=='__main__':main()
