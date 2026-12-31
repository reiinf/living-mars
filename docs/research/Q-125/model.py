"""Finite two-stream delta-scaled cloud radiation. Conditional frozen 4 μm proxy."""
from pathlib import Path
import math,sys,importlib.util,json,hashlib
import numpy as np
from scipy.linalg import expm
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q119=load('q125_q119',D/'Q-119/model.py');q114=load('q125_q114',D/'Q-114/model.py')
Q=q119.q101;P0=Q.p;g=P0.g;K0=q119.K0;SQ3=math.sqrt(3);MU_LW=1/1.66
IR=((5.,11.6,1.313,.484,.809),(11.6,20.,1.691,.516,.619),(20.,100.,.372,.437,.337))
def delta(t,w,g0):
 t,w,g0=np.broadcast_arrays(np.asarray(t,float),np.asarray(w,float),np.asarray(g0,float))
 if np.any(~np.isfinite(t+w+g0)) or np.any(t<0) or np.any((w<0)|(w>1)|(g0<0)|(g0>=1)):raise ValueError('finite nonnegative optical properties')
 f=g0*g0;d=1-w*f
 return t*d,w*(1-f)/d,g0/(1+g0)
def rt(t,w,g0,mu):
 """Exact homogeneous two-direction coefficients, stable at all finite depths."""
 t,w,g0=np.broadcast_arrays(np.asarray(t,float),np.asarray(w,float),np.asarray(g0,float))
 a=(1-w*(1+g0)/2)/mu;b=w*(1-g0)/(2*mu)
 k=np.sqrt(np.maximum(0,(a-b)*(a+b)));x=k*t
 # exp(-x) avoids overflow and tanh/expm1 resolves thin limits.
 v=np.exp(-x);th=-np.expm1(-2*x);den=k*(1+v*v)+a*th
 nz=k>0
 R=np.divide(b*th,den,out=np.zeros_like(t),where=nz);T=np.divide(2*k*v,den,out=np.zeros_like(t),where=nz)
 R=np.where(nz,R,b*t/(1+a*t));T=np.where(nz,T,1/(1+a*t))
 # Stable emissivity: R+T+E=1, absorbent zero-depth exact.
 E=1-R-T
 if np.any(np.minimum(R,np.minimum(T,E))<-2e-13):raise ArithmeticError('passivity of slab')
 return R,T,np.maximum(0,E)
def sw_slab(tau,omega,asym,mu,scaled=True):
 """Top illumination: diffuse reflection/transmission + direct source response.
    Thin base matrix exact, adding/doubling avoids thick exponent overflow."""
 if not math.isfinite(mu) or not 0<mu<=1:raise ValueError('solar angle')
 if scaled:t,w,g1=map(float,delta(tau,omega,asym))
 else:
  delta(tau,omega,asym);t,w,g1=tau,omega,asym
 a=SQ3/2*(2-w*(1+g1));b=SQ3/2*w*(1-g1)
 up=(1-SQ3*g1*mu)/2;dn=1-up
 if min(up,dn)<0:raise ValueError('quadrature direct scattering outside positive support')
 if t==0:return np.array([0.,1.,0.,0.,1.])
 # Dimensionless magnitudes of all matrix terms bounded .125 before exponent.
 depth=max(t*a,t/mu)
 if not math.isfinite(depth) or depth>1e12:raise ValueError('finite optical slant numerical support')
 n=max(0,math.ceil(math.log2(max(1,depth/.125))))
 h=math.ldexp(t,-n)
 M=expm(h*np.array([[-a,b,w*dn/mu],[-b,a,-w*up/mu],[0.,0.,-1/mu]]))
 R=-M[1,0]/M[1,1];T=1/M[1,1];su=-M[1,2]/M[1,1];sd=M[0,2]+M[0,1]*su;d=math.exp(-h/mu)
 for _ in range(n):
  den=(1-R)*(1+R);x=(sd+R*su*d)/den
  R,T,su,sd,d=R+T*T*R/den,T*T/den,su+T*(R*x+su*d),T*x+sd*d,d*d
 Er,Et,Ea=rt(t,w,g1,1/SQ3)
 if max(abs(R-Er),abs(T-Et))>5e-10:raise ArithmeticError('doubling analytic R,T check')
 if min(R,T,su,sd,d,1-su-sd-d,1-R-T)<-1e-10:raise ArithmeticError('negative optical packet')
 return np.array([R,T,su,sd,d])
def stack(R,T,up,dn,surfaceE,albedo,sky=0.):
 """Interface index 0 ground, 2 TOA. Positive adding elimination, no inverse thick matrix."""
 R=np.asarray(R);T=np.asarray(T);up=np.asarray(up);dn=np.asarray(dn);alb=albedo
 # U0 = surfaceE + alb D0; lower effective top reflectance and source.
 den0=1-alb*R[0];U_0src=(surfaceE+alb*dn[0])/den0;A0=alb*T[0]/den0
 Rl=R[0]+T[0]*A0;El=up[0]+T[0]*U_0src
 D1=(T[1]*sky+R[1]*El+dn[1])/(1-R[1]*Rl);U1=Rl*D1+El
 U0=U_0src+A0*D1;D0=T[0]*D1+R[0]*U0+dn[0]
 U2=R[1]*sky+T[1]*U1+up[1]
 return np.stack((U0,U1,U2)),np.stack((D0,D1,np.zeros_like(D1)+sky))
def sw(S,mu,alb,tau,active,omega=.98,asym=.8):
 tau=np.asarray(tau,float) if active else np.zeros(2)
 if not all(map(math.isfinite,(S,mu,alb))) or min(S,mu,alb)<0 or mu>1+1e-12 or alb>1 or (S>0 and mu<=0):raise ValueError('SW boundary')
 if S==0:return 0.,np.zeros(2),0.,dict(direct=np.zeros(3),U=np.zeros(3),D=np.zeros(3),coeff=np.zeros((2,5)))
 a=np.stack([sw_slab(t,omega,asym,mu) for t in tau]);R,T,su,sd,d=a.T
 direct=np.array([S*d[1]*d[0],S*d[1],S]);up=su*direct[1:];dn=sd*direct[1:]
 U,D=stack(R,T,up,dn,alb*direct[0],alb);ground=(1-alb)*(D[0]+direct[0]);heat=U[:2]+D[1:]+direct[1:]-U[1:]-D[:2]-direct[:2];ref=U[2]
 if min(ground,heat.min(),ref,U.min(),D.min())<-1e-8 or abs(ground+sum(heat)+ref-S)>1e-8:raise ArithmeticError('SW budget')
 return float(ground),heat,float(ref),dict(direct=direct,U=U,D=D,coeff=a)
def band_coeff():
 out=[]
 for b in q119.q89.bands:
  lo,hi=b['lo'],b['hi'];v=np.zeros(3)
  for l,h,e,w,ga in IR:
   f=max(0.,min(hi,10000/l)-max(lo,10000/h))/(hi-lo);v+=f*np.array([e,e*w,e*w*ga])
  out.append(v)
 full=np.array(out)
 return np.vstack((full[q119.q89.idx],full[q119.OUT],np.zeros(3)))
OP=band_coeff()
def ice(q):
 I=q119.ice(q)
 if not np.all(np.isfinite(I)) or np.min(I)<-1e-12 or np.any(q[:,7]>1e-12):raise ValueError('finite water-ice-only cloud; no liquid optics')
 return np.maximum(I,0)
def lw(Ts,T,q,active,scattering=True):
 I=ice(q);gt,pr=q119.gas_tau(T,q);ce=K0*I[:,None]*OP[:,0] if active else np.zeros_like(gt)
 cs=K0*I[:,None]*OP[:,1] if active else np.zeros_like(gt)
 if not scattering:ce=ce-cs;cs=np.zeros_like(cs)
 G=np.divide(OP[:,2],OP[:,1],out=np.zeros(len(OP)),where=OP[:,1]>0)[None,:]
 ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.broadcast_to(G,ext.shape);t,ww,gg=delta(ext,w,ga)
 R,Tr,Em=rt(t,ww,gg,MU_LW);B=q119.planck_full(np.r_[Ts,T]);src=Em*B[1:]
 U,D=stack(R,Tr,src,src,.96*B[0],.04);ground=float((D[0]-U[0]).sum());air=np.sum(U[:2]+D[1:]-U[1:]-D[:2],axis=1);olr=float(U[2].sum())
 if abs(ground+air.sum()+olr)>1e-9 or min(U.min(),D.min())<-1e-10:raise ArithmeticError('thermal optical budget')
 return ground,air,olr,dict(gt=gt,ce=ce,cs=cs,R=R,Tr=Tr,Em=Em,U=U,D=D,pr=pr,B=B)
def inventory(q,s,z):
 d=np.sum(q[:,0]-q[:,5],dtype=np.longdouble);w=np.sum(q[:,5],dtype=np.longdouble)+s[0,0]
 H=np.sum(q[:,4],dtype=np.longdouble)+s[0,1]+s[0,2]+np.longdouble(g)*np.longdouble(z)*(d+w)
 return np.array([d,w,H],dtype=np.longdouble)
def heat(q,s,z,S,mu,alb,dt,*,sw_active,lw_active,scattering=True):
 # Actual Q108 common moving moist hydrostatic phase closure allows Q114 momentum, Q101 zero-momentum.
 x,geo=q114.q108.geometry(q[None],np.array([z]));q=x[0];T=geo['T'][0];Ts,Td,_=Q.col.ground.surface_decode(s,P0,Q.CS,Q.CD);Ts=float(Ts[0]);Td=float(Td[0]);I=ice(q);tau=K0*2.5*I
 groundLW,airLW,olr,LW=lw(Ts,T,q,lw_active,scattering);eff,cloudSW,ref,SW=sw(S,mu,alb,tau,sw_active)
 ASR=S-ref;frac=q[:,0]-q[:,5];frac=frac/frac.sum();H=Q.q95.SENS*(Ts-T[0]);C=Q.q95.COND*(Ts-Td);F=.08*eff*frac+cloudSW+airLW;F[0]+=H;Fs=.92*eff+groundLW-H-C;Fd=C
 err=F.sum()+Fs+Fd-ASR+olr
 if abs(err)>1e-8:raise ArithmeticError('coupled radiative flux book')
 r=q.copy();ss=s.copy();r[:,4]+=dt*F;ss[0,1]+=dt*Fs;ss[0,2]+=dt*Fd;r,G1=q114.q108.geometry(r[None],np.array([z]));r=r[0];Q.col.ground.surface_decode(ss,P0,Q.CS,Q.CD)
 led=inventory(r,ss,z)-inventory(q,s,z);led[2]-=dt*(ASR-olr)
 if max(abs(led[:2]))>1e-8 or abs(led[2])>1e-3:raise ArithmeticError('actual endpoint energy')
 if np.any(r[:,0]!=q[:,0]) or np.any(r[:,1:4]!=q[:,1:4]) or np.any(r[:,5]!=q[:,5]):raise ArithmeticError('radiation moves no mass or momentum')
 dE=G1['E'][0]-geo['E'][0];work=geo['Pi'][0]*(G1['h'][0]-geo['h'][0]);phaseResidual=np.max(abs(dE-dt*F-np.array([-work,work])))
 if phaseResidual>2e-6:raise ArithmeticError('moving work budget')
 flux=dict(ASR=float(ASR),OLR=olr,surfaceHeat=float(Fs),layerHeat=F,deepHeat=float(Fd),reflection=ref,cloudSW=cloudSW,groundLW=groundLW,airLW=airLW,groundSW=.92*eff,airSW=.08*eff*frac+cloudSW,tau=tau,ice=I,T=T,endT=G1['T'][0],endIce=ice(r),endSurfaceT=float(Q.col.ground.surface_decode(ss,P0,Q.CS,Q.CD)[0][0]),ledger=np.asarray(led,float),work=float(work),workResidual=float(phaseResidual))
 return r,ss,flux,dict(**{'lw'+k:v for k,v in LW.items()},**{'sw'+k:v for k,v in SW.items()})
def scalar_dict(d):return {k:np.asarray(v).tolist() for k,v in d.items()}
def main():
 mesh,z0,_,_,_,_,sel=Q.inputs();lat=np.degrees(np.arcsin(mesh.xyz[:,2]));albedo=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 # All Q119 rejected states plus actual moving Q114 cold opening/local endpoint.
 specs=[('Q-101/spatial-case2.npz','q0','s0',0,sel),('Q-101/spatial-case2.npz','q','s',3600,sel),('Q-107/coarse_daytime.npz','q0','s0',0,None),('Q-107/coarse_daytime.npz','q','s',3600,None),('Q-107/lower_pressure.npz','q0','s0',0,None),('Q-107/lower_pressure.npz','q','s',3600,None),('Q-108/cold_cloud-cells.npz','initial_q',None,0,np.arange(320)),('Q-108/cold_cloud-cells.npz','final_q',None,1800,np.arange(320)),('Q-114/cold_seed-cumulative.npz','initial_q','initial_s',0,np.arange(320)),('Q-114/cold_seed-cumulative.npz','final_q','final_s',1200,np.arange(320))]
 Sun={t:q119.forcing_at(t,30.) for t in (0,3600,1800,1200)}
 allrows=[];cases=[];sources=set()
 for path,key,sk,t,ids in specs:
  sources.add(path);rec=Sun[t];S=Q.q83.sun(mesh,rec);zfile=D/path
  with np.load(zfile) as f:
   ids=f['ids'] if ids is None else ids
   for i,j0 in enumerate(ids):
    j=int(j0);q=f[key][i];z=float(f['z'][i]);I=ice(q);tau=K0*2.5*I
    if tau.sum()<=1e-8:continue
    s=f[sk][i:i+1] if sk else None
    s0=float(S[j]);mu=s0/rec[3];alb=float(albedo[j]);gg,c,ref,swdiag=sw(s0,mu,alb,tau,True)
    _,geo=q114.q108.geometry(q[None],np.array([z]));T=geo['T'][0]
    row=dict(path=path,key=key,sk=sk,index=i,id=j,time=t,tau=tau.tolist(),temperature=T.tolist(),S=s0,mu=mu,alb=alb,SW=[gg,*c,ref],pressure=float(g*q[:,0].sum()))
    try:q119.gas_tau(T,q);row['gasOK']=True
    except ValueError as e:row['gasOK']=False;row['gasGuard']=str(e)
    allrows.append(row)
    if row['gasOK'] and s is not None:cases.append((row,q.copy(),s.copy(),z))
 # Predeclared rule: for each source family Q101 Q107-modern Q107-thick Q114, earliest
 # eligible initial and final day/night endpoints nearest broad extreme tau, duplicates removed.
 selected=[]
 for fam in ('Q-101','Q-107/coarse','Q-107/lower','Q-114'):
  group=[x for x in cases if x[0]['path'].startswith(fam)]
  for day in (False,True):
   v=[x for x in group if (x[0]['S']>0)==day]
   if v:
    for x in (min(v,key=lambda a:sum(a[0]['tau'])),max(v,key=lambda a:sum(a[0]['tau']))):
     if all((x[0]['path'],x[0]['key'],x[0]['index'])!=(y[0]['path'],y[0]['key'],y[0]['index']) for y in selected):selected.append(x)
 thin_meta=json.loads((D/'Q-119/results.json').read_text())['cases'];thin=[]
 for c in thin_meta:
  path='Q-119/'+c['archive']['name'];sources.add(path)
  with np.load(D/path) as f:
   q=f['q'];s=f['s'];z=c['z'];S=c['illuminanceS'];mu=c['mu'];alb=c['albedo'];j=c['id']
   row=dict(path=path,key='q',sk='s',index=-1,id=j,time=c['timeSec'],tau=(K0*2.5*ice(q)).tolist(),temperature=c['openingT'],S=S,mu=mu,alb=alb,pressure=float(g*q[:,0].sum()),gasOK=True)
   thin.append((row,q.copy(),s.copy(),z))
 selected+=thin
 results=[]
 for k,(row,q,s,z) in enumerate(selected):
  name=f'case-{k:02d}';S=row['S'];mu=row['mu'];alb=row['alb'];dt=30.;ar=dict(q=q,s=s,z=z);out={}
  for config,sa,la,sc in [('clear',False,False,True),('sw_only',True,False,True),('lw_abs',False,True,False),('both',True,True,True)]:
   r,ss,F,X=heat(q,s,z,S,mu,alb,dt,sw_active=sa,lw_active=la,scattering=sc)
   ar.update({config+'_'+key:v for key,v in dict(q=r,s=ss,**F,**X).items()});out[config]=scalar_dict(F)
   if config=='clear':
    if not np.any(q[:,1:4]):
     qr,sr,fr,*_=Q.radiation(q,s,dt,S,alb)
     e=max(np.max(abs(qr-r)),np.max(abs(sr-ss)));assert e<5e-6;out[config]['Q101clearMax']=float(e)
    else:
     # Compare the Q114 spectral and contact source directly at actual moving state.
     _,a=q114.q108.geometry(q[None],np.array([z]));ts,td,_=Q.col.ground.surface_decode(s,P0,Q.CS,Q.CD)
     sr,aa,rr,_=q114.spectral(q[None],a,ts);frac=q[:,0]-q[:,5];frac=frac/frac.sum();H=Q.q95.SENS*(float(ts[0])-a['T'][0,0]);C=Q.q95.COND*(float(ts[0])-float(td[0]));f=.08*(1-alb)*S*frac+aa[0];f[0]+=H;fs=.92*(1-alb)*S+sr[0]-H-C
     e=max(np.max(abs(f-F['layerHeat'])),abs(fs-F['surfaceHeat']),abs(rr[0]-F['OLR']));assert e<1e-8;out[config]['Q114clearFluxMax']=float(e)
  # Half step recomputation without altered ice mass; if next-state fails inherited optics, report.
  r=q.copy();ss=s.copy();net=0
  half=[]
  for h in range(2):
   r,ss,F,_=heat(r,ss,z,S,mu,alb,15.,sw_active=True,lw_active=True);half.append([F['ASR'],F['OLR']]);net+=15*(F['ASR']-F['OLR'])
  err=inventory(r,ss,z)-inventory(q,s,z);err[2]-=net;assert max(abs(err[:2]))<1e-8 and abs(err[2])<1e-3
  ar.update(half_q=r,half_s=ss,half_toa=np.array(half),half_ledger=np.asarray(err,float))
  if row['index']==-1:
   oldF,_=q119.flux(q,s,S,mu,alb,True,True);row['Q119thinFlux']={x:scalar_dict(oldF)[x] for x in ('ASR','OLR','surfaceHeat','layerHeat')}
  row=dict(**row,z=z,heat=out)
  row['archive']=save(name,ar);results.append(row)
  print(name,row['path'],row['id'],sum(row['tau']),out['both']['surfaceHeat']-out['clear']['surfaceHeat'],out['both']['OLR']-out['clear']['OLR'],flush=True)
  (P/'checkpoint.json').write_text(json.dumps(results,indent=2,allow_nan=False))
 sources.update(('Q-119/model.py','Q-114/model.py','Q-108/model.py','Q-101/model.py','Q-89/model.py'))
 out=dict(scope='Conditional 4um/180K delta-scaled thick optical transport, no empirical thick cloud climate',rows=allrows,cases=results,sourceSha={x:hashlib.sha256((D/x).read_bytes()).hexdigest() for x in sorted(sources)},modelSha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'checkpoint.json').unlink(missing_ok=True)
def save(name,ar):
 # Deterministic Q119-equivalent archive in Q125 only.
 import zipfile,io
 p=P/(name+'.npz')
 with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(ar.items()):
   x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert p.stat().st_size<800000
 return dict(name=p.name,size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
if __name__=='__main__':main()
