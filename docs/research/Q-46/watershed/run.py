from model import *
from pathlib import Path
import hashlib,json,sys,re
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[3];MESA=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/q46-mesa')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
met={}
snapshot=json.loads((HERE.parents[1]/'Q-44/context/snapshot.json').read_text())
book={x['siteId']:x for x in snapshot['rows']}
def shrink(z,v,f):
 h,w=z.shape;shape=(h//f,f,w//f,f)
 return z.reshape(shape).mean((1,3)),v.reshape(shape).all((1,3))
def subbounds(b,shape,start,n):
 h,w=shape;west,east,north,south=[b[k] for k in ('west','east','north','south')];stepx=(east-west)/w;stepy=(north-south)/h
 return dict(west=west+start*stepx,east=west+(start+n)*stepx,north=north-start*stepy,south=north-(start+n)*stepy)
def run(name,z,v,b,source,save=False):
 print('start',name,z.shape,flush=True)
 a,p=analyze(z,v,b)
 met[name]=dict(**a,bounds=b,source=source)
 site=name.split('-')[0];row=book[site];mass=row['liquidOutsidePoreBookKgM2'] # one explicitly imagined 1m² source ONLY
 center=(z.shape[0]//2)*z.shape[1]+z.shape[1]//2
 if p['valid'].ravel()[center]:
  met[name]['one_m2_book_packet_sensitivity']=dict(snapshot_utc=snapshot['utc'],book_water_kg=mass,representative_source_area_m2=1.,source_assumption='single hypothetical source at center, no actual localization; water volume uses 1000 kg/m³; no cell or regional scaling; zero and half prescribed losses; no timing',ground_T_C=row['groundTempC'],cases=[packet(p['z'],p['area'],p['root'].ravel(),p['spill'],p['cap'],center,mass/1000.,row['groundTempC'],loss_m3=mass/1000.*f) for f in (0.,.5,1.)])
 if save:
  np.savez_compressed('/tmp/q46-mesa/'+name+'.npz',**p)
 print(name,'sec',round(a['seconds'],2),'capacity',a['cap_to_crop_m3'],'raw sink frac',a['raw_area_sink_fraction'],flush=True)
 return p
manifest=json.loads((ROOT/'assets/regional-atlas/manifest.json').read_text())
for site in manifest['sites']:
 name=site['id'];p=ROOT/'assets/regional-atlas'/f'{name}-mola.bin';checksum=sha(p);assert checksum==site['files'][p.name]['sha256']
 z=np.fromfile(p,'<i2').reshape(512,512).astype(float);v=np.ones(z.shape,bool)
 assert [int(z.min()),int(z.max())]==site['rangeM']
 b=site['bounds'];source={'dataset':'PDS MOLA 128ppd from repo regional atlas, regridded','sha256':checksum,'path':str(p.relative_to(ROOT))}
 full=run(name+'-mola-512',z,v,b,source,True)
 small=run(name+'-mola-core256',z[128:384,128:384],v[128:384,128:384],subbounds(b,z.shape,128,256),source)
 d=full['depth'][128:384,128:384]-small['depth'];assert np.min(d)>-1e-8
 a=small['area'];met[name+'-mola-nesting']=dict(inner_standalone_capacity_m3=float((small['depth']*a).sum()),inner_capacity_with_outer_context_m3=float((full['depth'][128:384,128:384]*a).sum()),max_added_depth_m=float(d.max()),cells_changed=int(np.count_nonzero(d>1e-8)),cells=int(d.size))
 del full,small
 for f in (2,4):zz,vv=shrink(z,v,f);run(name+'-mola-'+str(512//f),zz,vv,b,source)
expected_sha={'valles': {'dem': '6182f379ab1a267d580b26bf6fdbf8866145841c35eb3acbb89b745a9f210d84', 'mask': 'bb9f8df61474d25e71fa00722318cd387396ca1736605e1248821cc0de3d3af8', 'p90': '40d63527f2817efa4fca92c40fabb3cf650a78ca29ee0c4fbe17e8471ab44486'}, 'hellas': {'dem': '76b106a6ab2a8dd93eb9684f8bb723c7789bdce21dfd35b21f8371c0d3e77561', 'mask': 'bb9f8df61474d25e71fa00722318cd387396ca1736605e1248821cc0de3d3af8', 'p90': 'ea8cd6dd68483533565a4599b6941c6df9ce86a6faa5621fd49270b451bf0113'}}
if MESA.exists():
 q27=json.loads((HERE.parents[1]/'Q-27/sources.json').read_text())
 for name in ('valles','hellas'):
  fpaths={k:MESA/f'{name}-{k}.bin' for k in ('dem','mask','p90')}
  if not all(x.exists() for x in fpaths.values()):continue
  # Matching ENVI headers for actual crops, native coordinate origin (top-left corner).
  vals={k:re.search(r'map info = \{([^}]+)\}',p.with_suffix('.hdr').read_text()).group(1).split(', ') for k,p in fpaths.items()}
  assert vals['dem']==vals['mask']==vals['p90']
  for k,p in fpaths.items():
   hs=p.with_suffix('.hdr').read_text();assert 'samples = 2048' in hs and 'lines   = 2048' in hs and 'byte order = 0' in hs and ('data type = 1' if k=='mask' else 'data type = 4') in hs
   assert sha(p)==expected_sha[name][k],(name,k,'MESA bytes differ from recorded input')
  x,y,dx,dy=map(float,vals['dem'][3:7])
  z=np.fromfile(fpaths['dem'],'<f4').reshape(2048,2048).astype(float);mask=np.fromfile(fpaths['mask'],'u1').reshape(z.shape);p90=np.fromfile(fpaths['p90'],'<f4').reshape(z.shape)
  v=(mask==0)&np.isfinite(z)&(z>-9000)&(z<22000)&np.isfinite(p90)&(p90>=0)
  b=dict(west=math.degrees(x/R),east=math.degrees((x+2048*dx)/R),north=math.degrees(y/R),south=math.degrees((y-2048*dy)/R))
  source={'dataset':'Mitchell et al 2026 MESA v1 18m; predicted+group uncertainty mask','fileSHA256':{k:sha(p) for k,p in fpaths.items()},'files':q27['files'],'base':q27['base'],'window':[q27['sites'][name]['window'][0]-512,q27['sites'][name]['window'][1]-512,2048,2048],'native_valid_fraction':float(v.mean()),'p90_quantiles_m':np.percentile(p90[v],[10,50,90]).tolist()}
  for f in (4,8):
   zz,vv=shrink(z,v,f);n=2048//f
   outer=run(name+'-mesa-'+str(n),zz,vv,b,source,save=(f==4))
   start=n//4;sz=n//2
   inner=run(name+'-mesa-core'+str(sz)+'at'+str(f*18)+'m',zz[start:start+sz,start:start+sz],vv[start:start+sz,start:start+sz],subbounds(b,zz.shape,start,sz),source)
   i=inner['valid'];d=outer['depth'][start:start+sz,start:start+sz]-inner['depth']
   assert np.min(d[i])>-1e-6
   a=inner['area'];met[name+'-mesa-nesting'+str(f*18)+'m']=dict(inner_standalone_capacity_m3=float(np.sum(inner['depth']*a)),inner_capacity_with_outer_context_m3=float(np.sum(outer['depth'][start:start+sz,start:start+sz]*a)),max_added_depth_m=float(d[i].max()),cells_changed=int(np.count_nonzero(d[i]>1e-8)),cells=int(i.sum()))
   del outer,inner
(HERE/'results.json').write_text(json.dumps(met,indent=2,sort_keys=True,allow_nan=False)+'\n')
