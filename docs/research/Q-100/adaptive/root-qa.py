"""Actual anisotropic adaptive interface; independent parent area and phase ledger."""
import model as m,numpy as np,hashlib,json
from pathlib import Path
dx=.16;dy=.27;ny,nx=6,9;split=3
x=(np.arange(nx)+.5)*dx;y=(np.arange(ny)+.5)*dy;X,Y=np.meshgrid(x,y)
z=np.where(X<split*dx,.012*np.floor(Y/(3*dy)),.11+.045*(X-split*dx))
M=m.Mesh.initial(z,dx,dy,3,split);R=M.refine(np.flatnonzero(M.left))
rng=np.random.default_rng(1005);n=len(M.area);L=rng.uniform(.005,.2,n);I=rng.uniform(.006,.2,n);V=rng.uniform(0,.01,n)
ext=dict(W=L+I+V,C=rng.uniform(100,3000,n),L=L,I=I,V=V,Vg=rng.uniform(.01,2,n),Md=rng.uniform(.01,1,n),E=rng.uniform(-1e5,1e5,n));ints=dict(T=rng.uniform(250,280,n),h=rng.uniform(-1e4,1e4,n))
o,i,e,parents=m.remap(M,R,ext,ints)
assert abs(M.area.sum()-R.area.sum())<1e-14 and abs(M.interface_width-R.interface_width)<1e-14
for k in ext:assert np.max(abs(np.bincount(parents,weights=o[k],minlength=n)-ext[k]))<1e-7
assert all(np.array_equal(i[k],ints[k][parents]) for k in ints)
j0=(3,6);j=int(M.mapping[j0]);T=np.where(M.left,259.,282.);C=np.where(M.left,10000.,1600.)*M.area;Vg=8*M.area;RH=np.where(M.left,.92,.3)
src=m.b.Ice(j,float(M.z[j])+1.2,.25,1.3,800.,270.,.06)
p=[m.b.Power(0.,77.,6000.)]
r=m.simulate(M,src,j0,p,462000.,77.,13.,.37,T,C,0.,0.,volume=Vg,RH=RH,adaptive=True,adapt_dt=3.1)
assert r['max_error']['water_error']<1e-10 and r['max_error']['left_water_error']<1e-10 and r['max_error']['total_error']<1e-5
out=dict(oldTiles=n,childTiles=len(R.area),interfaceWidth=M.interface_width,remapErrors=e,adaptiveRegrids=len(r['regrids']),adaptiveFinalCells=len(r['mesh'].area),crossWaterKg=r['rows'][-1]['cross_water_signed'],errors=r['max_error'],sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
assert out['adaptiveRegrids']>0
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
