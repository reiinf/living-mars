"""Independent threshold-connectivity oracle and per-packet volume checks."""
from model import *
from scipy.ndimage import binary_propagation,binary_erosion
import json
from pathlib import Path
HERE=Path(__file__).resolve().parent
r=json.loads((HERE/'results.json').read_text())
count=0;cells_checked=0;maxrel=0.;maxabs=0.
def check(ok):
 global count
 count+=1
 if not ok:raise AssertionError(count)
def oracle(z,valid,filled):
 global cells_checked
 # Minimax fill at v iff connected to a crop/unknown boundary on the sublevel z<=v.
 boundary=valid&~binary_erosion(valid,structure=np.ones((3,3)),border_value=0)
 levels=np.unique(np.quantile(filled[valid],np.linspace(0,1,25)))
 for level in levels:
  allow=valid&(z<=level);seed=boundary&allow
  reached=binary_propagation(seed,mask=allow,structure=np.ones((3,3)))
  check(np.array_equal(reached,valid&(filled<=level)));cells_checked+=valid.sum()
bounds=dict(west=-.01,east=.01,north=.01,south=-.01)
z=np.full((17,17),30.);z[1:-1,1:-1]=0.;z[8,8]=-5.;z[0,8]=15.
m,a=analyze(z,np.ones(z.shape,bool),bounds)
check(np.all(a['filled'][1:-1,1:-1]==15));oracle(a['z'],a['valid'],a['filled'])
# breach via unknown tile: no artificial dam
valid=np.ones(z.shape,bool);valid[8,9]=False
m,a=analyze(z,valid,bounds);check(a['filled'][8,8]==z[8,8]);oracle(z,valid,a['filled'])
# oblique downhill plane has no fill, D8 and MFD differ.
yy,xx=np.mgrid[:17,:17];z=2*yy+xx*.4;m,a=analyze(z,np.ones(z.shape,bool),bounds)
check(m['cap_to_crop_m3']==0.);check(m['outlet_D8_MFD_L1_fraction']>.05);oracle(z,a['valid'],a['filled'])
rng=np.random.default_rng(20261230)
for _ in range(20):
 n=int(rng.integers(5,25));z=rng.integers(-15,30,size=(n,n)).astype(float);v=rng.random(z.shape)>.08;_,a=analyze(z,v,bounds)
 oracle(z,v,a['filled'])
for name,m in r.items():
 if 'shape' not in m:continue
 if 'largest_local_basin' not in m:continue
 b=m['largest_local_basin']
 if b:
  for x in b['packets']:
   check(abs(x['input_m3']-sum(x[k] for k in ('specified_loss_m3','frozen_unrouted_m3','retained_m3','unresolved_m3')))<1e-12*max(1,x['input_m3']))
   if 'reconstructed_m3' in x:
    err=abs(x['reconstructed_m3']-x['retained_m3']);maxabs=max(maxabs,err);maxrel=max(maxrel,err/max(1e-9,x['retained_m3']));check(err<1e-10*max(1,x['retained_m3']))
 for x in m.get('one_m2_book_packet_sensitivity',{}).get('cases',[]):
  check(abs(x['input_m3']-sum(x[k] for k in ('specified_loss_m3','frozen_unrouted_m3','retained_m3','unresolved_m3')))<1e-14)
  if 'reconstructed_m3' in x:check(abs(x['reconstructed_m3']-x['retained_m3'])<1e-10)
 for j in ('area_residual_D8_m2','area_residual_MFD_m2'):check(abs(m[j])<1e-10*m['area_km2']*1e6)
 p=Path('/tmp/q46-mesa')/(name+'.npz')
 if p.exists():
  with np.load(p) as a:
   z=a['z'];valid=a['valid'];filled=a['filled'];area=a['area'];rt=a['root']
   oracle(z,valid,filled)
   if b:
    iy,ix=b['cell'];rid=iy*z.shape[1]+ix;allow=(rt==rid)&(z<b['first_saddle_m']);seed=np.zeros(z.shape,bool);seed[iy,ix]=True
    reached=binary_propagation(seed,mask=allow,structure=np.ones((3,3)))
    check(np.array_equal(reached,allow))
    volume=float(np.sum((b['first_saddle_m']-z[allow])*area[allow]));check(abs(volume-b['capacity_m3'])<1e-10*max(1,volume))
    # independently find lowest saddle across catchment divide.
    boundary=binary_erosion(rt==rid,structure=np.ones((3,3)),border_value=0)^(rt==rid)
    heights=[]
    for cy,cx in zip(*np.where(boundary)):
     for dy,dx in DIRS:
      jy,jx=cy+dy,cx+dx
      if 0<=jy<z.shape[0] and 0<=jx<z.shape[1] and valid[jy,jx] and rt[jy,jx]!=rid:heights.append(max(z[cy,cx],z[jy,jx]))
    check(min(heights)==b['first_saddle_m'])
    # source cell minimum, no other root on strict descending path.
    check(z[iy,ix]==float(np.min(z[rt==rid])))
out=dict(checks=count,threshold_membership_cells_checked=int(cells_checked),packet_max_abs_volume_error_m3=maxabs,packet_max_relative_volume_error=maxrel)
(HERE/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
