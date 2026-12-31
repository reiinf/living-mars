"""Fixed NASA MCS raw profile reduction + measured 843/cm ice optical index brackets."""
from pathlib import Path
import csv,gzip,json,sys,hashlib,math
import numpy as np
from scipy.special import spherical_jn as jn,spherical_yn as yn
P=Path(__file__).resolve().parent;D=P.parent
SHA='d856134f60374ffbe7f01c5487f930dc22f4c4c45fe41250c15de92f83d362f5'
RI_SHA={140:'f8a0c7dfbf3556d22391fca768fc7681f20d9e0c322df13ee15da5c3f56c94fa',150:'dd1f8460d7b4fff5ab6700556c973bcc51d9f90ef5395e71a7458133c8de2afe',160:'216d75c8d84ee8922437f684d0c2d0e7ef1f092457bec075d99fee64be8132c8',170:'fe8d5ed7d1be579b75b5859e31858c2d86f376d165a4053aea3f4609b313bced',180:'a5521af71f54f9bc1fd3ff8e6c77e20e895decc8d5d62b0fd5b74901689b8757',190:'f27375edc50fa2f6d20d3009d5daae01c4bea0db66993ae5352269087b5cbb09',200:'c65350163816d0ec2758ab5db6b181498c94e5bbb4dd3e449dbcf8a10d5ec34b',210:'f328f751bc97e021a59ae50976769584251b64224a1bf1bfb5d69cbd03707497'}
NU=843.;LAM=10000/NU;DENS=917.
RADII=[1.,1.41,1.5,2.,3.,4.,35.]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def mie(r,n,k):
 # Mie coefficients via complex Riccati-Bessel; total extinction and absorption.
 x=2*np.pi*r/LAM;m=complex(n,k);v=np.arange(1,math.ceil(x+4*x**(1/3)+2)+1)
 def psi(v,z):return z*jn(v,z)
 def pd(v,z):return jn(v,z)+z*jn(v,z,True)
 c=x*(jn(v,x)+1j*yn(v,x));cd=jn(v,x)+1j*yn(v,x)+x*(jn(v,x,True)+1j*yn(v,x,True))
 p=psi(v,x);pp=pd(v,x);pm=psi(v,m*x);pmd=pd(v,m*x)
 a=(m*pm*pp-p*pmd)/(m*pm*cd-c*pmd);b=(pm*pp-m*p*pmd)/(pm*cd-m*c*pmd)
 e=2*np.sum((2*v+1)*(a+b).real)/x**2;s=2*np.sum((2*v+1)*(abs(a)**2+abs(b)**2))/x**2
 if not np.isfinite(e+s) or s<0 or e-s<-1e-10:raise ArithmeticError('Mie passivity')
 return np.array([e,e-s,s])
def raw_profiles(raw):
 raw=Path(raw);assert sha(raw)==SHA
 prev=None;lev=[];idx=0
 for row in csv.reader(raw.open()):
  if len(row)==77 and row[0].strip()=='0':
   if prev is not None:idx+=1;yield idx,prev,np.array(lev)
   prev=row;lev=[]
  elif prev is not None and len(row)==15 and row[0].strip()=='0':lev.append(list(map(float,row)))
 if prev is not None:yield idx+1,prev,np.array(lev)
def segments(raw):
 q15=json.load(gzip.open(D/'Q-15/clouds/mcs.json.gz','rt'));valid={v['index']:v for v in q15['eligibleProfiles']};proof=[];meta=[]
 total=0
 for idx,r,L in raw_profiles(raw):
  total+=1;assert len(L)==105
  f=lambda i:float(r[i])
  chosen=(f(7)==f(38)==f(39)==0 and f(43) in (0,1) and f(33)>0 and 0<f(34)<=.25*f(33) and f(30)>0 and f(29)>=max(.003,3*f(30)))
  A=L[:-1];B=L[1:];ok=(A[:,0]==0)&(B[:,0]==0)&(A[:,1]>B[:,1])&(B[:,1]>0)&(B[:,12]>A[:,12])&(A[:,12]>=0)&(np.minimum(A[:,8],B[:,8])>=0)
  op=A[ok];ep=B[ok];expected=np.sum((ep[:,12]-op[:,12])*(op[:,8]+ep[:,8])*.5)
  if not chosen or expected<=0:assert idx not in valid;continue
  assert idx in valid
  # Persist only selected adjacent segment endpoints (index, p Pa, T K, T uncertainty,
  # cloud extinction / km, uncertainty, altitude km); full source is reproducible by SHA.
  for a,b in zip(op,ep):proof.append([idx,*a[[1,2,3,8,9,12]],*b[[1,2,3,8,9,12]]])
  meta.append([idx,*[f(i) for i in [4,12,13,10,33,34,29,30]]])
 assert total==433 and len(meta)==233
 return np.array(meta),np.array(proof)
def moments(meta,E):
 X=[]
 for row in meta:
  idx=row[0];A=E[E[:,0]==idx];a=A[:,1:7];b=A[:,7:];dz=b[:,5]-a[:,5];k0=a[:,3];k1=b[:,3];tau=dz*(k0+k1)/2;tot=np.sum(tau)
  # exact ∫ linear(y) linear(k) dx; for pressure take ln p as Q15.
  def inte(y0,y1):return dz*(2*y0*k0+y0*k1+y1*k0+2*y1*k1)/6
  tv=(a[:,1]>0)&(b[:,1]>0)&(a[:,2]>0)&(b[:,2]>0)
  wt=tau[tv];tt=np.sum(inte(a[:,1],b[:,1])[tv])/wt.sum() if wt.sum()>0 else float('nan')
  tt_err=np.sum(inte(a[:,2],b[:,2])[tv])/wt.sum() if wt.sum()>0 else float('nan')
  zmean=np.sum(inte(a[:,5],b[:,5]))/tot;lnp=np.sum(inte(np.log(a[:,0]),np.log(b[:,0])))/tot
  def below(p):
   q=np.clip(np.log(a[:,0]/p)/np.log(a[:,0]/b[:,0]),0,1);u=1-q
   return float(np.sum(dz*u*(k0+(k1-k0)*(q+1)/2))/tot)
  X.append([idx,tot,tt,tt_err,wt.sum()/tot,zmean,math.exp(lnp),below(row[5]*.5)])
 return np.array(X)
def optical(files):
 # Retain exact surrounding 843/cm laboratory rows, not entire data.
 brackets=[];out=[]
 for T,f in zip(RI_SHA,files):
  assert sha(f)==RI_SHA[T];d=np.loadtxt(f,comments='#');order=np.argsort(d[:,0]);d=d[order];i=np.searchsorted(d[:,0],NU);lo,hi=d[i-1:i+1]
  assert lo[0]<=NU<=hi[0];brackets.append([T,*lo,*hi])
 for t,*l in brackets:
  lo,hi=np.array(l).reshape(2,5);w=(NU-lo[0])/(hi[0]-lo[0]);interp=lo+w*(hi-lo);_,n,dn,k,dk=interp
  for r in RADII:
   vals=mie(r,n,k);corn=np.array([mie(r,n+sn*dn,k+sk*dk) for sn in (-1,1) for sk in (-1,1)])
   coef=3/(4*DENS*r*1e-6);out.append([t,r,n,dn,k,dk,*vals,vals[0]*coef,corn[:,0].min()*coef,corn[:,0].max()*coef])
 return np.array(brackets),np.array(out)
def save_npz(path,**arr):
 import zipfile,io
 p=Path(path)
 with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(arr.items()):
   x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert p.stat().st_size<800000
 return dict(name=p.name,size=p.stat().st_size,sha256=sha(p))
if __name__=='__main__':
 meta,S=segments(sys.argv[1]);M=moments(meta,S);print('MCS',meta.shape,S.shape,M.shape,'missing',np.count_nonzero(~np.isfinite(M)))
 print('range',M.min(0),M.max(0));J,O=optical(sys.argv[2:]);print('Mie',O[:,9].min(),O[:,9].max())
 print(save_npz(P/'measurements.npz',metadata=meta,segments=S,moments=M,opticalBrackets=J,optical=O))
