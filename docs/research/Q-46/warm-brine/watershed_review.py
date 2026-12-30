"""Independent geometry and packet audit: does not modify watershed files."""
import hashlib, json, math, sys
from pathlib import Path
import numpy as np
P=Path(__file__).parent
sys.path.insert(0,str(P.parent/'watershed'))
import model as m
root=P.parents[3]; src=json.loads((P.parent/'watershed/results.json').read_text())
ctx=json.loads((P.parents[1]/'Q-44/context/snapshot.json').read_text())
book={r['siteId']:r for r in ctx['rows']}
atlas=json.loads((root/'assets/regional-atlas/manifest.json').read_text())
R=3396190.;N=0;worst={'area_rel':0.,'packet_abs_m3':0.,'raw_route_relative_slope':0.};source_hashes={}
def check(ok):
 global N
 N+=1
 if not ok:raise AssertionError(N)
for key,x in src.items():
 if 'shape' not in x:continue
 b=x['bounds'];n,w=x['shape'];A=R**2*math.radians(b['east']-b['west'])*(math.sin(math.radians(b['north']))-math.sin(math.radians(b['south'])))
 if x['valid_cells']==n*w:
  err=abs(x['area_km2']*1e6/A-1);worst['area_rel']=max(worst['area_rel'],err);check(err<1e-10)
 for p in x.get('one_m2_book_packet_sensitivity',{}).get('cases',[]):
  vol=book[key.split('-')[0]]['liquidOutsidePoreBookKgM2']/1000
  check(p['input_m3']==vol)
  res=abs(vol-sum(p[k] for k in ('specified_loss_m3','frozen_unrouted_m3','retained_m3','unresolved_m3')));worst['packet_abs_m3']=max(worst['packet_abs_m3'],res);check(res<1e-12)
  if p['level_m'] is not None:check(abs(p['reconstructed_m3']-p['retained_m3'])<1e-9)
  if key.startswith('olympus'):check(p['retained_m3']==0.)
 s=x['source'];name=key.split('-')[0]
 if 'sha256' in s:
  f=root/s['path'];sha=hashlib.sha256(f.read_bytes()).hexdigest();check(sha==s['sha256']);source_hashes[str(f.relative_to(root))]=sha
 elif 'fileSHA256' in s:
  for k,h in s['fileSHA256'].items():
   f=Path('/tmp/q46-mesa')/f'{name}-{k}.bin';sha=hashlib.sha256(f.read_bytes()).hexdigest();check(sha==h);source_hashes[f'{name}-{k}.bin']=sha
 f=Path('/tmp/q46-mesa')/(key+'.npz')
 if f.exists():
  with np.load(f) as a:
   z=a['z'];valid=a['valid'];raw=a['raw'];n,w=z.shape
   rng=np.random.default_rng(42)
   ids=np.flatnonzero(raw.ravel()>=0);ids=rng.choice(ids,size=min(100,len(ids)),replace=False)
   dy=R*math.radians((b['north']-b['south'])/n); dlon=math.radians((b['east']-b['west'])/w)
   lat=lambda i:math.radians(b['north']-(i+.5)*(b['north']-b['south'])/n)
   for i in ids:
    y,x=divmod(i,w);j=raw[y,x];u,v=divmod(j,w);check(z[u,v]<z[y,x])
    # Compute actual exact great-circle distance; model local equirectangular approximation should agree.
    def slope(a,b0):
     if not (0<=a<n and 0<=b0<w and valid[a,b0]):return -math.inf
     q=math.sin((lat(a)-lat(y))/2)**2+math.cos(lat(a))*math.cos(lat(y))*math.sin(dlon*(b0-x)/2)**2
     dist=2*R*math.asin(math.sqrt(q))
     return (z[y,x]-z[a,b0])/dist
    actual=slope(u,v);best=max(slope(y+dy0,x+dx0) for dy0,dx0 in m.DIRS)
    err=abs(actual/best-1);worst['raw_route_relative_slope']=max(worst['raw_route_relative_slope'],err);check(err<1e-5)
# Independent constructed two internal basins; first saddle 5, crop escape threshold 20.
z=np.full((7,9),20.,dtype=float)
z[3,2]=0.;z[3,3]=5.;z[3,4]=5.;z[3,5]=-2.;z[3,6]=4.
b=dict(west=-.01,east=.01,north=.01,south=-.01)
v=np.ones(z.shape,bool)
r,a=m.analyze(z,v,b)
i=3*9+2;j=3*9+5
check(a['root'].ravel()[i]==i and a['root'].ravel()[j]==j)
check(a['spill'][i]==5. and a['spill'][j]==5.)
check(a['filled'][3,2]==20. and a['filled'][3,5]==20.)
cap0=5.*a['area'][3,2];cap1=7.*a['area'][3,5]+1.*a['area'][3,6]
check(abs(a['cap'][i]-cap0)<1e-9);check(abs(a['cap'][j]-cap1)<1e-9)
p=m.packet(z,a['area'],a['root'].ravel(),a['spill'],a['cap'],i,2*cap0,5.)
check(p['retained_m3']==cap0);check(p['unresolved_m3']==cap0);check(p['level_m']==5.)
out={'checks':N,'worst':worst,'verified_hashes':source_hashes,'synthetic':{'first_saddle_m':5.,'filled_crop_m':20.,'cap_left_m3':cap0,'cap_right_m3':cap1,'packet':p}}
(P/'watershed-review.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
