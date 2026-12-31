"""Exact Q130 cloud batch in actual Q126 + optional exact geometry reuse.
All prior operators untouched outside scoped execution; no physical changes.
"""
from pathlib import Path
import sys,importlib.util,inspect,hashlib,contextlib
from collections import OrderedDict
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
EXPECTED={'Q-126/optics.py':'04de8ba88925e46e4bb0b9a2be7e66c664f3fb686401bcb9fb49f9abd7241e18','Q-126/experiment.py':'8906f4a0499afa66b155401e9cd61a519e6231b44f91b74b27cfcaf713ed892f','Q-130/model.py':'d97b8184fe5af7d0972d171514336acca7ada04cf41463a3d0fe41514364a741','Q-114/model.py':'172b022cb84cfe18e483901132cea8d962010c85f55e5159af8fa3eb5f3af9e8','Q-114/experiment.py':'383ff3e3536753f8271f76cc40e800d4f4de41b4d8d641617c00db8553ca98cd','Q-124/accelerated.py':'d68d79b677f1c757dab0a570de85903df5878d567ba5985b74335327f1c3f817','Q-101/model.py':'49673e247fbbb0cdac1a9d7459e8febc2450d04d910b0a4ad477fefeae83099e'}
for f,h in EXPECTED.items():
 if hashlib.sha256((D/f).read_bytes()).hexdigest()!=h:raise RuntimeError('source changed '+f)
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
# Actual Q126 driver imports generic optics and Q114 under its usual module names.
sys.path.insert(0,str(D/'Q-126'));driver=load('q136_q126driver',D/'Q-126/experiment.py');import optics as prior
assert Path(prior.__file__).resolve()==D/'Q-126/optics.py'
x=prior.prior;coupled=prior.coupled;q108=coupled.q108;q101=coupled.q101;q89=q101.q89;q95=coupled.q95;BASE_HEAT=prior.BASE;BASE_SPECTRAL=coupled.spectral
q130=load('q136_q130',D/'Q-130/model.py')
assert np.array_equal(q130.OP,prior.q125.OP) and q130.K0==prior.q125.K0

def moist_lw(Ts,T,q):
 # Actual Q101 per-wet-column clear spectral expressions, vectorized over
 # independent columns. No substitution by slightly different Q125 clear
 # formula. Keep Python scalar Ts**4 operation (array power differs on some
 # architectures) and all original guards. Q95 dry path stays original.
 s=q[:,:,0];W=q[:,:,5];D0=s-W;V=q[:,:,6]
 if np.any(D0<=0) or np.any(W/D0>.01):raise ValueError('trace dry optical range: total water <=1% dry mass')
 T=np.asarray(T,float)
 if np.any((T<q89.TT[0])|(T>q89.TT[-1])) or np.any(~((Ts>=1)&(Ts<=500))):raise ValueError('spectral T domain')
 Pb=q101.g*s.sum(1);Pi=q101.g*s[:,1];mid=np.column_stack(((Pb+Pi)/2,Pi/2))/100;xgas=q101.XC*q101.p.R*D0/(q101.p.R*D0+q101.p.Rv*V);pr=mid*(xgas+(1-xgas)*.75)/(.95+.05*.75)
 if np.any((pr<q89.PP[0])|(pr>q89.PP[-1])):raise ValueError('spectral pressure midpoint outside table')
 tf=T.ravel();pf=pr.ravel();it=np.clip(np.searchsorted(q89.TT,tf)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pf)-1,0,len(q89.PP)-2);ft=(tf-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pf/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];a=fp[:,None];K=q89.K;k0=K[it,ip]+a*(K[it,ip+1]-K[it,ip]);k1=K[it+1,ip]+a*(K[it+1,ip+1]-K[it+1,ip]);k=10**(k0+f*(k1-k0));N=q101.XC*D0.ravel()[:,None]/q101.MM*q89.NA/1e4
 absorp=(-np.expm1(-1.66*N*k)).reshape(len(q),2,-1);al,au=absorp[:,0],absorp[:,1];Bs=q89.planck_groups(Ts);Bt=q89.planck_groups(tf).reshape(len(q),2,-1);Bl,Bu=Bt[:,0],Bt[:,1];eps=.96;Di=au*Bu;Ds=al*Bl+(1-al)*Di;Us=eps*Bs+(1-eps)*Ds;Ui=(1-al)*Us+al*Bl;Utop=(1-au)*Ui+au*Bu;down=Ds.sum(axis=1)
 # Preserve original scalar evaluation sequence eps*SIG*Ts**4 (not
 # eps*(SIG*Ts**4)); Ts in original Q114 loop passed Python float.
 up=np.array([eps*q89.SIG*float(t)**4 for t in Ts])+(1-eps)*down;surf=down-up;low=(Us+Di-Ui-Ds).sum(axis=1);upper=(Ui-Utop-Di).sum(axis=1);olr=Utop.sum(axis=1)+eps*(np.array([q89.SIG*float(t)**4 for t in Ts])-np.ascontiguousarray(Bs).sum(axis=1));assert np.all(abs(surf+low+upper+olr)<1e-10)
 return surf,np.column_stack((low,upper)),olr,pr

def spectral(q,a,Ts,p0=coupled.p,wet_chunk=None):
 # Identical original Q114 trace check and dry branch. Wet branch only
 # replaced by independently batch-evaluated exact Q101 clear optics.
 if np.any(q[:,:,5]/(q[:,:,0]-q[:,:,5])>.01):raise ValueError('trace Q101 dry-opacity limit 1%')
 dry=~np.any(q[:,:,5]>0,axis=1);sf=np.zeros(len(q));af=np.zeros((len(q),2));olr=sf.copy();pr=af.copy()
 if np.any(dry):sf[dry],af[dry],olr[dry],_,_,pr[dry]=q95.layers_lw(Ts[dry],a['T'][dry],a['s'][dry])
 if np.any(~dry):
  ix=np.flatnonzero(~dry);chunk=len(ix) if wet_chunk is None else wet_chunk
  if not isinstance(chunk,int) or chunk<=0:raise ValueError('positive wet optical chunk')
  for start in range(0,len(ix),chunk):
   sel=ix[start:start+chunk];sf[sel],af[sel],olr[sel],pr[sel]=moist_lw(Ts[sel],a['T'][sel],q[sel])
 return sf,af,olr,pr

def cloud_heat(q,s,z,m,record,omega,enabled,p0=coupled.p):
 # Derived from actual Q126 cloud_heat with only the cloud rows batched
 # (Q130), source algebra/clear branches unchanged and same guard order.
 q,a=q108.geometry(q,z,p0);dt=record[0];Ts,Td,L=coupled.ground.surface_decode(s,p0,coupled.CS,coupled.CD);S=coupled.q101.q83.sun(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 I=q108.constituent(q)[:,:,2];cloud=np.any(I>0,axis=1);tau=prior.q125.K0*2.5*I
 if not enabled or not np.any(cloud):
  out,ss,led,fr=BASE_HEAT(q,s,z,m,record,omega,enabled,p0);fr.update(cloudTau=tau,cloudActive=cloud,cloudSW=np.zeros((m.n,2)),cloudReflection=np.zeros(m.n),cloudLWDelta=np.zeros((m.n,3)),cloudSWDelta=np.zeros((m.n,3)));return out,ss,led,fr
 sr,ar,olr,pr=coupled.spectral(q,a,Ts,p0);ASR=(1-alb)*S;frac=q[:,:,0]-q[:,:,5];frac=frac/frac.sum(axis=1)[:,None];H=coupled.q95.SENS*(Ts-a['T'][:,0]);C=coupled.q95.COND*(Ts-Td);F=dt*(.08*ASR[:,None]*frac+ar);F[:,0]+=dt*H;Fs=dt*(.92*ASR+sr-H-C);Fd=dt*C
 csw=np.zeros((m.n,2));cref=np.zeros(m.n);clw=np.zeros((m.n,3));cswd=np.zeros((m.n,3));i=np.flatnonzero(cloud)
 gl,al,orr,LW=q130.lw(Ts[i],a['T'][i],q[i],True,True);mu=S[i]/record[3];eff,cloudSW,ref,SW=q130.sw(S[i],mu,alb[i],tau[i],True)
 oldASR=ASR[i];newASR=S[i]-ref;clw[i]=np.column_stack((gl-sr[i],al-ar[i]));cswd[i]=np.column_stack((.92*(eff-oldASR),.08*(eff-oldASR)[:,None]*frac[i]+cloudSW));csw[i]=cloudSW;cref[i]=ref
 ASR[i]=newASR;olr[i]=orr;pr[i]=LW['pr'];F[i]=dt*(.08*eff[:,None]*frac[i]+cloudSW+al);F[i,0]+=dt*H[i];Fs[i]=dt*(.92*eff+gl-H[i]-C[i]);Fd[i]=dt*C[i]
 out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;out,_=q108.geometry(out,z,p0);coupled.ground.surface_decode(ss,p0,coupled.CS,coupled.CD);led=coupled.account(q,out,z,m,omega,p0)
 err=F.sum(axis=1)+Fs+Fd-dt*(ASR-olr)
 if np.max(abs(err))>1e-6:raise ArithmeticError('Q126 actual Q125 TOA source book')
 if not np.array_equal(out[:,:,:4],q[:,:,:4]) or not np.array_equal(out[:,:,5],q[:,:,5]):raise ArithmeticError('radiation moves no mass/momentum')
 return out,ss,led,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*C,spectralPressure=pr,cloudTau=tau,cloudActive=cloud,cloudSW=dt*csw,cloudReflection=dt*cref,cloudLWDelta=dt*clw,cloudSWDelta=dt*cswd)

def copy_geometry(q,a):
 # Q108 geometry returns Q copy and dictionary; only s is view of Q.
 # Preserve original alias for s (other fields are independent arrays).
 Q=q.copy();b={k:v.copy()for k,v in a.items()};b['s']=Q[:,:,0];return Q,b

@contextlib.contextmanager
def scoped(p0,*,clouds=True,fast=True,candidate=True,cache=True,wet_chunk=None):
 if coupled.heat is not BASE_HEAT or coupled.spectral is not BASE_SPECTRAL:raise RuntimeError('nested Q136 scope unsupported')
 if not candidate:
  with prior.scoped(p0,clouds=clouds,fast=fast):yield {}
  return
 # Actual Q124 scope must be the one selected by Q126 as well.
 book={};memo=OrderedDict();stats=dict(hits=0,misses=0,bypasses=0,entries=0,peakRawBytes=0)
 try:
  coupled.spectral=spectral if wet_chunk is None else lambda q,a,Ts,p0=coupled.p: spectral(q,a,Ts,p0,wet_chunk=wet_chunk)
  if clouds:coupled.heat=cloud_heat
  with prior.opt.exact_session(p0,probe=True) if fast else contextlib.nullcontext():
   orig=q108.geometry;step=q108.step;gg=step.__globals__;gorig=gg['geometry'];pkey=prior.opt.key_parameters(p0);mkey=prior.opt.key_parameters(q108.p)
   def cached(q,z,pp=q108.p):
    # Strict exact key restricted to actual 320-cell C-contiguous dtype
    # binary64 arrays and immutable original p0. Fallback for other shapes,
    # dtype/strides/params. Successful exact only; no invalid caching.
    if pp is not p0 or prior.opt.key_parameters(pp)!=pkey or prior.opt.key_parameters(q108.p)!=mkey or not (isinstance(q,np.ndarray) and q.dtype==np.float64 and q.shape==(320,2,8) and q.flags.c_contiguous and isinstance(z,np.ndarray) and z.dtype==np.float64 and z.shape==(320,) and z.flags.c_contiguous):
     stats['bypasses']+=1;return orig(q,z,pp)
    key=q.tobytes(),z.tobytes();r=memo.get(key)
    if r is not None:
     stats['hits']+=1;memo.move_to_end(key);return copy_geometry(*r)
    r=orig(q,z,pp);memo[key]=copy_geometry(*r);stats['misses']+=1
    if len(memo)>16:memo.popitem(last=False)
    # Track raw ndarray/key bytes separately, excluding Python overhead.
    size=sum(sum(map(len,k))+v[0].nbytes+sum(a.nbytes for i,a in v[1].items()if i!='s') for k,v in memo.items());stats['peakRawBytes']=max(stats['peakRawBytes'],size)
    return r
   try:
    if cache:q108.geometry=cached;gg['geometry']=cached
    yield stats
   finally:
    q108.geometry=orig;gg['geometry']=gorig;stats['entries']=len(memo);memo.clear()
 finally:coupled.heat=BASE_HEAT;coupled.spectral=BASE_SPECTRAL
