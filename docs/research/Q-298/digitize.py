"""Reproducible approximate digitization of openly served Springer figure
previews, not tables or reconstructed hidden text. Do not copy figures to
repository. Local source PNGs can be supplied or fetched from public links.
Axes and color windows are explicitly recorded for independent checking."""
from pathlib import Path
import hashlib,json,numpy as np,urllib.request,io,argparse
from PIL import Image
P=Path(__file__).resolve().parent
BASE='https://media.springernature.com/m1200/springer-static/image/art%3A10.1007%2Fs10765-022-03023-y/MediaObjects/10765_2022_3023_Fig{}_HTML.png'
SHA={12:'1217bf1e2342d2a6aa01495e94707164be1f1dfe262a868553bdf6a6bdd2cbfb',13:'4d8325008b93f35b9e59812d4ee9c7a6d3178ef4a23d83ee44edfa612fb7f2a9',14:'bc0c27f50469d7d71ad5797da42c4c158877b323b2f06e5ce52c35995dcebb06'}
COL={'blue':np.array([68,114,196]),'orange':np.array([237,125,49]),'grey':np.array([165,165,165]),'green':np.array([112,173,71])}
AX={12:dict(x=(125.5,1159.5),xval=(200.,340.),y=(16.5,786.),yval=(850.,500.)),13:dict(x=(110.,1181.5),xval=(200.,1000.),y=(10.,652.5),yval=(.075,.025)),14:dict(x=(138.5,1149.),xval=(200.,1000.),y=(15.4,769.5),yval=(8e-8,2e-8))}
def val(fig,axis,x):
 c=AX[fig];a,b=c[axis];v,w=c[axis+'val'];return v+(w-v)*(x-a)/(b-a)
def pix(fig,axis,x):
 c=AX[fig];a,b=c[axis];v,w=c[axis+'val'];return a+(b-a)*(x-v)/(w-v)
def mask(A,c,xlo,xhi,ylo,yhi,tol=30.):
 xlo=max(0,int(xlo));xhi=min(A.shape[1],int(xhi));ylo=max(0,int(ylo));yhi=min(A.shape[0],int(yhi));box=A[ylo:yhi,xlo:xhi];d=np.linalg.norm(box-COL[c],axis=2);v,u=np.where(d<tol);return u+xlo,v+ylo

def marker(A,fig,c,p,roughY,force=None):
 x=pix(fig,'x',p);xx,yy=mask(A,c,round(x)-8,round(x)+9,round(roughY)-10,round(roughY)+11,30 if fig==13 else 25)
 if force is None:
  assert len(yy)>35,(fig,c,p,len(yy));y=float(np.mean(yy));method='local colored marker centroid';unc=4.
 else:
  xl,xh,yl,yh=force;u,v=mask(A,c,xl,xh,yl,yh,33.);assert len(v)>20,(fig,c,p,len(v));coef=np.linalg.lstsq(np.c_[u,np.ones(len(u))],v,rcond=None)[0];y=float(coef[0]*x+coef[1]);method='neighboring colored straight segment (overplotted marker)';unc=6.;
  # The curve is plotted as straight segments between markers. Save raw
  # window and regression residual as graphics uncertainty, not lab error.
  rms=float(np.sqrt(np.mean((v-(coef[0]*u+coef[1]))**2)))
 out=dict(P_Pa=p,pixelX=x,pixelY=y,value=float(val(fig,'y',y)),pixelUncertainty=unc,nVisibleMarkerPixels=len(yy),readoutUncertainty=abs(val(fig,'y',y+unc)-val(fig,'y',y)),method=method,searchY=roughY)
 if force is not None:out.update(lineWindow=force,lineN=len(v),lineSlope=float(coef[0]),lineIntercept=float(coef[1]),lineRMSpx=rms)
 return out

def cluster(A,c,rho,band,window):
 u,v=mask(A,c,*window,20.);assert len(v)>100
 x=(float(min(u))+float(max(u)))/2;y=(float(min(v))+float(max(v)))/2
 # These are graphical cluster midpoints, not mean of overlapping samples.
 return dict(rho=rho,band=band,window=window,exactColoredPixels=len(v),pixelBounds=[int(min(u)),int(max(u)),int(min(v)),int(max(v))],pixelCenter=[x,y],T_K=float(val(12,'x',x)),cp_JkgK=float(val(12,'y',y)),rawExtentT_K=[float(val(12,'x',min(u))),float(val(12,'x',max(u)))],rawExtentCp_JkgK=[float(val(12,'y',max(v))),float(val(12,'y',min(v)))],note='graphical center of colored cluster incl overlapping markers; raw extent incl marker width, not reported sample uncertainty')

DATA13={'blue':([200,400,600,800,1000],[591,397,294,168,73],{400:[140,335,420,585],600:[680,874,180,285],1000:[930,1157,75,165]}),'orange':([200,400,600,800,1000],[581,397,293,176,96],{1000:[930,1155,95,172]}),'grey':([400,600,800,1000],[505,238,156,95],{}),'green':([400,600,800,1000],[309,227,144,74],{})}
DATA14={'blue':([200,400,600,800,1000],[685,515,422,314,229],{}),'orange':([200,400,600,800,1000],[617,426,319,199,117],{}),'grey':([400,600,800,1000],[645,430,366,315],{}),'green':([400,600,800,1000],[400,323,246,181],{})}
SER={'blue':dict(rho=1540,band='warm',Tband=[296,297]),'orange':dict(rho=1540,band='cold',Tband=[239,244]),'grey':dict(rho=1660,band='warm',Tband=[306,308]),'green':dict(rho=1660,band='cold',Tband=[239,242])}

def main(images=None):
 A={};source=[]
 for n in (12,13,14):
  data=(Path(images)/f'hi{n}.png').read_bytes()if images else urllib.request.urlopen(BASE.format(n),timeout=30).read();digest=hashlib.sha256(data).hexdigest();assert digest==SHA[n],(n,digest);A[n]=np.array(Image.open(io.BytesIO(data)).convert('RGB')).astype(float);source.append(dict(fig=n,url=BASE.format(n),sha256=digest,pixels=list(A[n].shape[:2][::-1]),access='public figure preview, not full text'))
 cp=[cluster(A[12],'orange',1540,'cold',[400,470,510,560]),cluster(A[12],'orange',1540,'warm',[810,850,270,321]),cluster(A[12],'blue',1660,'cold',[402,465,470,513]),cluster(A[12],'blue',1660,'warm',[865,910,230,295])]
 data={}
 for n,ds in ((13,DATA13),(14,DATA14)):
  series=[]
  for c,(pp,yy,forced) in ds.items():
   rows=[marker(A[n],n,c,p,y,forced.get(p))for p,y in zip(pp,yy)];series.append(dict(color=c,**SER[c],rows=rows))
  data[str(n)]=series
 out=dict(sourceDOI='10.1007/s10765-022-03023-y',source=source,axes=AX,cp=cp,conductivity=data['13'],diffusivity=data['14'],note='approximate figure readout, explicit pixel calibration/overplot diagnostics; no extrapolation, no exact raw lab table claim; diffusivity derivative consistency only, not independent experiment')
 (P/'measurements.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--images');a=ap.parse_args();main(a.images)
