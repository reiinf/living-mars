"""Heldout anisotropic base geometry, different interface and finite wet/cold gas."""
import model as m,numpy as np,hashlib,json
from pathlib import Path
dx=.19;dy=.27;ny,nx=4,10;split=4
x=(np.arange(nx)+.5)*dx;y=(np.arange(ny)+.5)*dy;X,Y=np.meshgrid(x,y)
z=np.where(X<split*dx,.017*np.floor(X/(2*dx))+.02*np.floor(Y/(2*dy)),.1+.05*(X-split*dx))
M=m.Mesh(z,dx,dy,2,split);K=m.Mesh(z,dx,dy,2,split,True)
# Every physical segment counted once, widths and centers independently checked.
assert abs(M.area.sum()-nx*ny*dx*dy)<1e-14 and abs(M.interface_width-ny*dy)<1e-14 and K.interface_width==0
for a,c,axis,d,w in M.edges:
 ra=M.rect[a];rc=M.rect[c];aa=(ra[0]+ra[1])/2 if axis==1 else (ra[2]+ra[3])/2;cc=(rc[0]+rc[1])/2 if axis==1 else (rc[2]+rc[3])/2
 assert abs(d-abs(cc-aa)*(dx if axis==1 else dy))<1e-14
 overlap=min(ra[3],rc[3])-max(ra[2],rc[2]) if axis==1 else min(ra[1],rc[1])-max(ra[0],rc[0])
 assert abs(w-overlap*(dy if axis==1 else dx))<1e-14
j=int(M.mapping[2,7]);T=np.where(M.left,259.,282.);C=np.where(M.left,12000.,2000.)*M.area;V=7*M.area;RH=np.where(M.left,.92,.3)
src=m.b.Ice(j,float(M.z[j])+1.2,.25,1.3,800.,270.,.06)
p=[m.b.Power(0.,77.,6000.)]
r=m.simulate(M,src,p,462000.,77.,13.,.37,T,C,0.,0.,volume=V,RH=RH)
k=m.simulate(K,src,p,462000.,77.,13.,.37,T,C,0.,0.,volume=V,RH=RH)
assert k['rows'][-1]['cross_water_signed']==0 and k['rows'][-1]['cross_water_gross']==0
assert r['max_error']['water_error']<1e-10 and r['max_error']['left_water_error']<1e-10 and r['max_error']['total_error']<1e-5
out=dict(cells=len(M.area),faces=len(M.edges),interfaceWidth=M.interface_width,crossWaterKg=r['rows'][-1]['cross_water_signed'],cutExact=True,errors=r['max_error'],cutErrors=k['max_error'],sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
