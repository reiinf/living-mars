"""Public NASA PDS detached TIMAP bytes; no global raster is retained.
Two actual Q116 footprints, and independent InSight point for scale context."""
from pathlib import Path
import math,json,hashlib,importlib.util,sys,subprocess,re,concurrent.futures,io,zipfile,tempfile
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q116=load('q158_q116','Q-116/model.py')
BASE='https://pds-geosciences.wustl.edu/mgs/mgs-m-tes-5-timap-v1/mgst_9001/data/'
SOURCES={k:BASE+'global_ti_'+k+'_2007.img'for k in ('day','night','msk_day','msk_night')}
def sha(b):return hashlib.sha256(b).hexdigest()
def arch(path,ar):
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6)as zz:
  for k,v in sorted(ar.items()):
   b=io.BytesIO();np.save(b,np.asarray(v),allow_pickle=False);zi=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));zi.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(zi,b.getvalue())
def window(bounds):
 n,s,w,e=[bounds[k]for k in('north','south','west','east')]
 lo=math.floor((90-n)*20);hi=math.ceil((90-s)*20)-1;left=math.floor((w+180)*20);right=math.ceil((e+180)*20)-1
 if not(0<=lo<=hi<3600 and 0<=left<=right<7200):raise ValueError('TES domain')
 return lo,hi,left,right
def request(k,region,win):
 r0,r1,c0,c1=win;sz=1 if k.startswith('msk')else 2;first=(r0*7200+c0)*sz;last=((r1*7200+c1)+1)*sz-1;length=3600*7200*sz
 url=SOURCES[k]
 with tempfile.TemporaryDirectory()as tmp:
  h=Path(tmp)/'headers';b=Path(tmp)/'bin';cmd=['curl','-fsSL','--retry','2','--max-time','35','--range',f'{first}-{last}','-D',str(h),'-o',str(b),url]
  subprocess.run(cmd,check=True)
  hdr=h.read_text();raw=b.read_bytes();m=re.findall(r'(?im)^content-range:\s*bytes\s+(\d+)-(\d+)/(\d+)',hdr)
  if not m or tuple(map(int,m[-1]))!=(first,last,length) or len(raw)!=last-first+1:raise IOError(('mismatched range',k,region,m,len(raw)))
  etag=re.findall(r'(?im)^etag:\s*(.+)$',hdr)
  a=np.zeros((r1-r0+1,c1-c0+1),dtype=np.uint8 if sz==1 else np.int16)
  for ri,r in enumerate(range(r0,r1+1)):
    st=(r*7200+c0)*sz-first;en=st+(c1-c0+1)*sz;a[ri]=np.frombuffer(raw[st:en],dtype='u1'if sz==1 else '>i2')
  if sz==1 and not np.all((a==0)|(a==1)):raise ValueError('mask range')
  if sz==2 and not np.all((a==0)|((a>=5)&(a<=5000))):raise ValueError('inertia units/endianness')
  return dict(product=k,region=region,url=url,label=url.replace('.img','.lbl'),byteRange=[first,last],fullBytes=length,rangeSHA256=sha(raw),selectedSHA256=sha(a.astype('u1'if sz==1 else '>i2').tobytes()),etag=etag[-1].strip()if etag else None,values=a.tolist()),np.frombuffer(raw,dtype=np.uint8).copy()
def overlap(fp,win):
 # Exact latitude-longitude box overlap on reference sphere, area ratio;
 # use PDS 0.05° tiles without interpolating subpixel structure.
 n,s,w,e=[fp['bounds'][k]for k in('north','south','west','east')]
 ny,nx=fp['A'].shape;lat=np.linspace(n,s,ny+1);lon=np.linspace(w,e,nx+1);r0,r1,c0,c1=win
 weights=np.zeros((ny,nx,r1-r0+1,c1-c0+1))
 for i,j in np.ndindex(ny,nx):
  for ri,r in enumerate(range(r0,r1+1)):
   N=min(lat[i],90-r/20);S=max(lat[i+1],90-(r+1)/20)
   if N<=S:continue
   for ci,c in enumerate(range(c0,c1+1)):
    W=max(lon[j],c/20-180);E=min(lon[j+1],(c+1)/20-180)
    if E<=W:continue
    weights[i,j,ri,ci]=math.radians(E-W)*(math.sin(math.radians(N))-math.sin(math.radians(S)))
  den=weights[i,j].sum()
  direct=math.radians(lon[j+1]-lon[j])*(math.sin(math.radians(lat[i]))-math.sin(math.radians(lat[i+1])))
  if abs(den-direct)>1e-14*max(1.,direct) or den<=0:raise ValueError('overlap closure')
  weights[i,j]/=den
 return weights

def main():
 regs={}
 for site,shift in [('hellas',(2,-2)),('valles',(0,0))]:
  fp=q116.footprint(site,shift=shift);bounds=fp['bounds'];regs[site]=dict(bounds=bounds,win=window(bounds),fp=fp)
 # InSight point is actual in situ context, separate not calibration for Hellas.
 # NASA landing location 4.5024N 135.6234E (reference source in README).
 lat,lon=4.5024,135.6234;r=math.floor((90-lat)*20);c=math.floor((lon+180)*20);regs['insight']=dict(bounds=dict(latitude=lat,longitude=lon),win=(r,r,c,c))
 futures={};raws={};rows=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=8)as ex:
  for name,z in regs.items():
   for k in SOURCES:
    futures[ex.submit(request,k,name,z['win'])]=(name,k)
  for f in concurrent.futures.as_completed(futures):
   name,k=futures[f];meta,raw=f.result();raws[name+'_'+k]=raw;regs[name][k]=np.array(meta['values']);rows.append(meta);print(name,k,meta['values'],flush=True)
 samples=[]
 for name,x in regs.items():
  d=dict(region=name,bounds=x['bounds'],window=x['win'],day=x['day'].tolist(),night=x['night'].tolist(),mask_day=x['msk_day'].tolist(),mask_night=x['msk_night'].tolist())
  if name!='insight':
   fp=x['fp'];weights=overlap(fp,x['win']);raws[name+'_weights']=weights;raws[name+'_A']=fp['A'];raws[name+'_z']=fp['z'];d.update(MOLA_SHA=fp['sha'],parent=fp['parent'],area=float(fp['A'].sum()),fineShape=list(fp['A'].shape))
   for k in ('day','night'):
    valid=(x['msk_'+k]==1)&(x[k]>=5);support=np.sum(weights*valid,axis=(-2,-1));val=np.sum(weights*x[k]*valid,axis=(-2,-1));cell=np.divide(val,support,out=np.zeros_like(val),where=support>0)
    # Strictly no infill: any partially unsupported cell is not fully valid.
    d[k+'_validAreaFractionByCell']=support.tolist();d[k+'_conditionalMeanByCell']=[[float(cell[i,j])if support[i,j]>0 else None for j in range(cell.shape[1])]for i in range(cell.shape[0])];d[k+'_completeByCell']=(support>1-1e-12).tolist();d[k+'_footprintCoverage']=float(np.sum(fp['A']*support)/fp['A'].sum());d[k+'_validAreaWeightedMean']=float(np.sum(fp['A']*val)/np.sum(fp['A']*support))if np.sum(fp['A']*support)>0 else None
  samples.append(d)
 # Store only bounded requested ranges, no global raster or unrelated articles.
 arch(P/'tes-slices.npz',raws)
 (P/'observations.json').write_text(json.dumps(dict(dataset='MGS-M-TES-5-TIMAP-V1.0; DOI 10.17189/1519489',pdsMetadata='https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=MGS-M-TES-5-TIMAP-V1.0',products=sorted(rows,key=lambda a:(a['region'],a['product'])),footprints=samples,archiveSHA=sha((P/'tes-slices.npz').read_bytes())),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
