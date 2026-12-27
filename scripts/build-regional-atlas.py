#!/usr/bin/env python3
"""Build atlas from bounded PDS MOLA 128ppd DEM row ranges and verified 1km Viking derivative."""
import argparse, concurrent.futures as cf, hashlib, json, math, re, subprocess
from pathlib import Path
import numpy as np
from PIL import Image
ROOT=Path(__file__).resolve().parents[1]
PDS='https://pds-geosciences.wustl.edu/mgs/mgs-m-mola-5-megdr-l3-v1/mgsl_300x/meg128/'
CAT='https://pds-geosciences.wustl.edu/missions/mgs/megdr.html'
VIKING='https://upload.wikimedia.org/wikipedia/commons/1/1f/Mars_Viking_MDIM21_ClrMosaic_1km.jpg'
VSHA='47824122f0d0ddb38743d756ad0af60673cdd5a7'
SITES={'valles':(-13.9,-58.6),'hellas':(-42.4,70.5),'olympus':(18.4,-134)}
K=math.pi*3396/180; N=1024; H=512; PP=128; W=11520; RECORD=W*2
Image.MAX_IMAGE_PIXELS=250_000_000
def sha(p,kind='sha256'):
 h=hashlib.new(kind)
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024**2),b''):h.update(b)
 return h.hexdigest()
def get(url,path,span=None):
 if path.exists():return
 dest=path.with_suffix(path.suffix+'.tmp')
 cmd=['curl','-LsS','--fail','--retry','2','--max-time','130']
 if span:cmd+=['-r',span,'-D',str(path)+'.headers']
 subprocess.run(cmd+[url,'-o',str(dest)],check=True);dest.rename(path)
def geometry(lat,lon):
 row0=round((90-lat)*PP)-N//2;row1=row0+N; north=90-row0/PP;south=90-row1/PP;mid=(north+south)/2
 cols=round(N/math.cos(math.radians(mid))); col0=round((lon%360)*PP-cols/2);col1=col0+cols;west=90*(col0//(90*PP))
 assert col1<=west*PP+W
 parts=[]
 for stripe,top in [('88n',88),('44n',44),('00n',0),('44s',-44)]:
  st=round((90-top)*PP);a,b=max(st,row0),min(st+44*PP,row1)
  if b>a:parts.append((f'megt{stripe}{west:03}hb',top,west,a-st,b-st,col0-west*PP,col1-west*PP))
 return {'west':col0/PP-(360 if lon<0 else 0),'east':col1/PP-(360 if lon<0 else 0),'north':north,'south':south},cols,parts
def fetchPart(cache,p):
 product,top,west,start,end,x0,x1=p;label=cache/(product+'.lbl');get(PDS+label.name,label);txt=label.read_text()
 for key,val in [('LINES','5632'),('LINE_SAMPLES','11520'),('RECORD_BYTES','23040'),('SAMPLE_BITS','16'),('SAMPLE_TYPE','MSB_INTEGER'),('MAP_RESOLUTION','128.0'),('MAXIMUM_LATITUDE',f'{top}.0'),('WESTERNMOST_LONGITUDE',f'{west}.0')]:
  assert re.search(r'^\s*'+key+r'\s*=\s*'+re.escape(val)+r'(?:\s|$)',txt,re.M),(label,key,val)
 first,last=start*RECORD,end*RECORD-1;file=cache/f'{product}-{start}-{end}.bin';get(PDS+product+'.img',file,f'{first}-{last}')
 assert re.search(rf'(?im)^content-range:\s*bytes {first}-{last}/129761280\s*$',Path(str(file)+'.headers').read_text().strip())
 assert file.stat().st_size==last-first+1
 z=np.fromfile(file,dtype='>i2').reshape((end-start,W))[:,x0:x1].copy();assert z.min()>-10000 and z.max()<23000
 return z,{'product':PDS+product+'.img','label':PDS+label.name,'labelSha256':sha(label),'range':[first,last],
   'sourceRows':[start,end],'sourceCols':[x0,x1],'rangeSha256':sha(file),'bytes':file.stat().st_size}
def shaded(z):
 stops=np.array([[-9000,110,101,83],[-5000,160,139,112],[-2500,182,156,121],[0,207,174,128],[5000,211,157,101],[10000,176,112,71],[16000,178,132,107],[22000,250,231,201]],dtype=float)
 rgb=np.stack([np.interp(z,stops[:,0],stops[:,i]) for i in [1,2,3]],axis=-1);dy,dx=np.gradient(z*3,K/PP*1000)
 lit=(.707+.5*dx-.5*dy)/np.sqrt(1+dx**2+dy**2);return Image.fromarray(np.clip(rgb*np.clip(.57+.70*lit,.32,1.18)[...,None],0,255).astype(np.uint8))
def build(cache,out):
 out.mkdir(parents=True,exist_ok=True)
 jobs={id:geometry(*s) for id,s in SITES.items()};v=cache/'viking.jpg'
 with cf.ThreadPoolExecutor(5) as pool:
  vfuture=pool.submit(get,VIKING,v)
  futures={id:[pool.submit(fetchPart,cache,p) for p in j[2]] for id,j in jobs.items()}
  vfuture.result();assert sha(v,'sha1')==VSHA and v.stat().st_size==36708552;im=Image.open(v);assert im.size==(21339,10670)
  result=[]
  for id,(lat,lon) in SITES.items():
   b,cols,_=jobs[id];data=[f.result() for f in futures[id]]
   z=np.concatenate([x[0] for x in data]);assert z.shape==(N,cols)
   # Longitude compression only, to nearly square ground coverage at centre latitude.
   sq=np.array(Image.fromarray(z.astype(np.float32)).resize((N,N),Image.Resampling.BOX))
   img=out/f'{id}-mola.webp';shaded(sq).save(img,quality=86,method=6)
   dem=out/f'{id}-mola.bin';z=np.rint(np.array(Image.fromarray(sq).resize((H,H),Image.Resampling.BOX))).astype('<i2');z.tofile(dem)
   d=1100/K;dl=d/math.cos(math.radians(lat));vb={'west':lon-dl,'east':lon+dl,'north':lat+d,'south':lat-d}
   w,h=im.size;crop=((vb['west']+180)/360*w,(90-vb['north'])/180*h,(vb['east']+180)/360*w,(90-vb['south'])/180*h);assert crop[0]>=0 and crop[2]<=w
   vi=out/f'{id}-viking.webp';im.resize((1200,1200),Image.Resampling.LANCZOS,box=crop).save(vi,quality=86,method=6)
   files={p.name:{'bytes':p.stat().st_size,'sha256':sha(p)} for p in (img,dem,vi)}
   result.append({'id':id,'lat':lat,'lon':lon,'bounds':b,'overviewBounds':vb,'gridSize':H,'imageSize':N,'rangeM':[int(z.min()),int(z.max())],'sampleSpacingKm':K*(b['north']-b['south'])/H,'overviewSize':1200,'overviewSpacingKm':2200/1200,'products':[x[1] for x in data],'files':files});print(id,files,flush=True)
 manifest={'schema':1,'projection':'Simple cylindrical, north up/east positive; approximate square at centre latitude, R=3396 km; true geographic bounds retained','mola':{'source':PDS,'catalog':CAT,'dataset':'MGS-M-MOLA-5-MEGDR-L3-V1.0','sourcePixelsPerDegree':128,'nativeNSMetres':K*1000/PP,'note':'Ranges read from native up to 128 ppd interpolation between MOLA tracks. Hillshade fixed SW, vertical exaggeration 3x for legibility; color means height only.'},'viking':{'source':VIKING,'catalog':'https://astrogeology.usgs.gov/search/map/mars_viking_colorized_global_mosaic_232m','sha1':VSHA,'bytes':v.stat().st_size,'sourceSize':list(im.size),'note':'Public ~1km JPEG derivative, downsampled; not the native 232m product'},'sites':result}
 (out/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--cache',type=Path,required=True);p.add_argument('--output',type=Path,default=ROOT/'assets'/'regional-atlas');a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True);build(a.cache,a.output)

