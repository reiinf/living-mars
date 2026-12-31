"""Q127 variable dry composition + actual Q130/Q125 cloud radiation kernels.
Q131 observation scope diagnosis. Explicit frozen-cloud conditional branch,
never modern physical calibration; no IX changes.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q127=load('q133_q127',D/'Q-127/model.py');q130=load('q133_q130',D/'Q-130/model.py');q121=q127.q121;q114=q127.q114;q84=q127.q84;q89=q127.q89;q83=q127.q83;q95=q127.q95;ground=q127.ground;p=q127.p;Ri=q127.Ri;cpi=q127.cpi;G=q127.G;OMEGA=q127.OMEGA;CS=q127.CS;CD=q127.CD;M=q127.M
# Q131 module uses its own observations.py and archived measurement extract.
sys.path.insert(0,str(D/'Q-131'))
try:q131=load('q133_q131',D/'Q-131/model.py')
finally:sys.path.pop(0)
base=q130.base;OP=q130.OP;K0=q130.K0;sha=lambda x:hashlib.sha256(x).hexdigest()
MODES={'clear':(False,False,True),'sw_only':(True,False,True),'lw_abs':(False,True,False),'both':(True,True,True)}
COL=['iceTotalKgM2','I_lower','I_upper','T_lower','T_upper','PsPa','PiPa','heightInterfaceM','conditionalCloudMeanHeightKm','conditionalCloudGeoPressurePa','conditionalCloudMeanT','lat','sza','Ls','Q125SWtau4um','coldLabProxyMin843','coldLabProxyMax843','massToSampleUpperStressRatio','actualTLabSupported','actualTtau843r3','gate_Ls','gate_Ps','gate_T','gate_z','gate_pcent','gate_tau3um','gate_group','groupN']

def sun_angles(m,record):
 h,tm,ls,S,ob=record;d=math.asin(math.sin(math.radians(ob))*math.sin(math.radians(ls)));lon=-2*math.pi*tm/q83.SOL;normal=np.array([math.cos(d)*math.cos(lon),math.cos(d)*math.sin(lon),math.sin(d)]);cos=m.xyz@normal
 return q83.sun(m,record),np.maximum(0.,cos),np.degrees(np.arccos(np.clip(cos,-1,1)))

def scope_diagnosis(q,a,z,m,record):
 """Use actual variable-EOS geometry, Q131 observational_context and Mie.
 Q131 fixed-mixture diagnose(q) must NOT be called on these q8 states.
 Non-positive cloud rows are finite sentinels, not observations. Positive
 row lab-unsupported tau843 is -1, never a zero claim or clipped T.
 """
 I=q130.ice(q);tot=I.sum(1);T=a['T'];Pb=a['Pb'];Pi=a['Pi'];h=a['h'];scale=a['PiInt']/(G*a['s']);zm=np.column_stack((scale[:,0]*(1-Pi/(Pb-Pi)*np.log(Pb/Pi)),h+scale[:,1]))/1000;logpm=np.column_stack(((Pb*np.log(Pb)-Pi*np.log(Pi))/(Pb-Pi)-1,np.log(Pi)-1));lat=np.degrees(np.arcsin(m.xyz[:,2]));S,mu,sza=sun_angles(m,record);Ls=record[2]
 rows=np.zeros((len(q),len(COL)));rows[:,19]=-1.;positive=tot>1e-12
 for i in np.flatnonzero(positive):
  tm=float(I[i]@T[i]/tot[i]);Z=float(I[i]@zm[i]/tot[i]);Pc=float(np.exp(I[i]@logpm[i]/tot[i]));valid=bool(np.all((T[i,I[i]>0]>=q131.TN[0]-1e-10)&(T[i,I[i]>0]<=q131.TN[-1]+1e-10)));tau=float(sum(I[i,j]*q131.kappa(float(T[i,j]),3.) for j in range(2) if I[i,j]>0)) if valid else -1.
  gate,n=q131.observed_context(Ls,float(lat[i]),float(sza[i]),float(Pb[i]),tm,Z,Pc,tau if valid else None)
  rows[i]=[tot[i],*I[i],*T[i],Pb[i],Pi[i],h[i],Z,Pc,tm,lat[i],sza[i],Ls,tot[i]*K0*2.5,tot[i]*q131.KMIN,tot[i]*q131.KMAX,tot[i]/q131.MASS_BOUND,float(valid),tau,*[float(v) for v in gate],n]
 return rows,positive

def require_cloud_scope(rows,positive,cloud_mode,scope):
 if cloud_mode not in MODES:raise ValueError('known conditional cloud radiative mode')
 if scope not in ('conditional_frozen','sample_context_only'):raise ValueError('explicit conditional cloud optical scope required')
 if scope=='sample_context_only' and cloud_mode!='clear':
  # Necessary sample consistency, not sufficient for empirical validation. All
  # positive rows with active radiative clouds must match full Q131 context.
  if np.any(positive & ((rows[:,18]!=1)|(~np.all(rows[:,20:27]==1,axis=1)))):raise ValueError('Q131 sampled observation/lab cloud scope failed; no calibrated cloud claim')

def gas_tau(q,C,a,Ts):
 # Actual Q127 per-species column and effective pressure guard used as input;
 # Q130.lw's fixed-R gas_tau cannot consume varying C, so pass the derived
 # actual gas rank tau to the original Q125/Q130 optical algebra below.
 xd,xw,xc,pr,N=q127.optical_properties(q,C,a,Ts,'trace_gas_only');tf=a['T'].ravel();pf=pr.ravel();it=np.clip(np.searchsorted(q89.TT,tf)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pf)-1,0,len(q89.PP)-2);ft=(tf-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pf/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];g=fp[:,None];K=q89.K;k0=K[it,ip]+g*(K[it,ip+1]-K[it,ip]);k1=K[it+1,ip]+g*(K[it+1,ip+1]-K[it+1,ip]);k=10**(k0+f*(k1-k0));gt=np.column_stack((N.ravel()[:,None]*k,np.zeros((2*len(q),len(base.q119.OUT)+1)))).reshape(len(q),2,-1)
 return gt,dict(xd=xd,xw=xw,xc=xc,pr=pr,N=N)

def lw_from_tau(Ts,T,I,gt,active,scattering=True):
 # Actual Q130 batch LW calculation with explicit gas rank array parameter.
 # Only the gas input is replaced; no monkey patch or fixed-R phase call.
 ce=K0*I[:,:,None]*OP[:,0] if active else np.zeros_like(gt);cs=K0*I[:,:,None]*OP[:,1] if active else np.zeros_like(gt)
 if not scattering:ce=ce-cs;cs=np.zeros_like(cs)
 G0=np.divide(OP[:,2],OP[:,1],out=np.zeros(len(OP)),where=OP[:,1]>0)[None,None,:];ext=gt+ce;w=np.divide(cs,ext,out=np.zeros_like(ext),where=ext>0);ga=np.broadcast_to(G0,ext.shape);t,ww,gg=base.delta(ext,w,ga);R,Tr,Em=base.rt(t,ww,gg,base.MU_LW);B=base.q119.planck_full(np.column_stack((Ts,T)).ravel()).reshape(len(I),3,-1);src=Em*B[:,1:]
 U,D0=q130.stack(R,Tr,src,src,.96*B[:,0],.04);surf=(D0[:,0]-U[:,0]).sum(-1);air=np.sum(U[:,:2]+D0[:,1:]-U[:,1:]-D0[:,:2],axis=2);olr=U[:,2].sum(-1)
 if np.any(abs(surf+air.sum(1)+olr)>1e-9) or min(U.min(),D0.min())<-1e-10:raise ArithmeticError('thermal optical budget')
 return surf,air,olr,dict(gt=gt,ce=ce,cs=cs,R=R,Tr=Tr,Em=Em,U=U,D=D0,B=B)

def heat(q,C,s,z,m,record,Rs,Cps,cloud_mode='both',scope='conditional_frozen'):
 q,a=q121.geometry(q,C,z,Rs,Cps);dt=record[0];Ts,Td,_=ground.surface_decode(s,p,CS,CD);S,mu,sza=sun_angles(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 diag,pos=scope_diagnosis(q,a,z,m,record);require_cloud_scope(diag,pos,cloud_mode,scope);sa,la,sc=MODES[cloud_mode]
 I=q130.ice(q);tau=K0*2.5*I;gt,op=gas_tau(q,C,a,Ts);slw,alw,olr,LW=lw_from_tau(Ts,a['T'],I,gt,la,sc);eff,cloudSW,ref,SW=q130.sw(S,mu,alb,tau,sa)
 ASR=S-ref;frac=C.sum(-1);frac=frac/frac.sum(axis=1)[:,None];H=q95.SENS*(Ts-a['T'][:,0]);Cd=q95.COND*(Ts-Td);F=dt*(.08*eff[:,None]*frac+cloudSW+alw);F[:,0]+=dt*H;Fs=dt*(.92*eff+slw-H-Cd);Fd=dt*Cd
 if np.max(abs(F.sum(1)+Fs+Fd-dt*(ASR-olr)))>1e-6:raise ArithmeticError('coupled radiative flux book')
 out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;out,b=q121.geometry(out,C,z,Rs,Cps);ground.surface_decode(ss,p,CS,CD);w,phi,err,prod=q127.account(q,a,out,b,z)
 if not (np.array_equal(out[:,:,0],q[:,:,0]) and np.array_equal(out[:,:,1:4],q[:,:,1:4]) and np.array_equal(out[:,:,5],q[:,:,5])):raise ArithmeticError('radiation moves no mass or momentum')
 # Preserve actual Q131 scope decision at endpoint too, not just input.
 dpost,ppos=scope_diagnosis(out,b,z,m,record);require_cloud_scope(dpost,ppos,cloud_mode,scope)
 # Keep only representative optical samples; full scalar flux per cell.
 ids=[]
 for cloudy in (False,True):
  for day in (False,True):
   ii=np.flatnonzero((pos==cloudy)&((S>0)==day))
   if len(ii):ids.extend([int(ii[np.argmin(tau[ii].sum(1))]),int(ii[np.argmax(tau[ii].sum(1))])])
 ids=np.asarray(sorted(set(ids)),int);spect={k:v[ids] for k,v in LW.items()};spect.update({k:v[ids] for k,v in SW.items() if k not in ('U','D')});spect.update(swU=SW['U'][ids],swD=SW['D'][ids]);spect.update(opticalSample=ids)
 return out,ss,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*Cd,heatW=w,heatPhi=phi,reflected=dt*ref,cloudSW=dt*cloudSW,surfaceLW=dt*slw,airLW=dt*alw,groundSW=dt*.92*eff,airSW=dt*(.08*eff[:,None]*frac+cloudSW),cloudTau=tau,cloudDiag=diag,cloudPostDiag=dpost,**op),[err,prod],spect

def step(q,C,s,z,m,record,omega=OMEGA,Rs=Ri,Cps=cpi,*,K=1000.,r=3e-6,k=3e-7,cloud_mode='both',scope='conditional_frozen',fall=True,settle=True,horizontal=True):
 dt=record[0]
 if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('finite positive step/omega')
 if not np.isfinite(r) or not .1e-6<=r<=35e-6:raise ValueError('Q107 radius domain')
 q,a,B0,J0,jg0=q127.book(q,C,s,z,m,omega,Rs,Cps)
 q,C,vd=q121.vertical(q,C,z,m,dt,K,r,fall,omega,Rs,Cps)
 q,s,hd,he,spect=heat(q,C,s,z,m,record,Rs,Cps,cloud_mode,scope);q,s,gd,ge=q127.exchange(q,C,s,z,m,dt,k,r,settle,Rs,Cps)
 q,a,Bl,Jl,jgl=q127.book(q,C,s,z,m,omega,Rs,Cps);res=Bl-B0;res[:,-2]-=hd['ASR']-hd['OLR']
 if np.max(abs(res[:,:-2]))>1e-8 or np.max(abs(res[:,-2]))>1e-4 or np.max(abs(res[:,-1]))>2e-2:raise ArithmeticError('complete local column ground budget')
 ql=q.copy();Cl=C.copy();sl=s.copy()
 if horizontal:q,C,fd=q121.horizontal(q,C,z,m,dt,omega,Rs,Cps)
 else:
  n=m.n;e=len(m.l);z2=np.zeros((e,2));fd=dict(F=z2,FX=np.zeros((e,2,9)),FE=z2,FJP=z2,FJA=z2,St=z2,Si=z2,W=np.zeros(n),phi=np.zeros(n),phase=np.zeros((n,2,9)),localE=0.,localJ=0.,workProduct=0.,donor=0.,ac=0.,iterations=0)
 q,a,B1,J1,jg1=q127.book(q,C,s,z,m,omega,Rs,Cps);q127.optical_properties(q,C,a,ground.surface_decode(s,p,CS,CD)[0],'trace_gas_only');df,pf=scope_diagnosis(q,a,z,m,record);require_cloud_scope(df,pf,cloud_mode,scope)
 if (fall or settle) and np.any(q[:,:,7]>1e-12):raise ValueError('atmosphere liquid not supported by Q107 settling closure')
 led=dict(**vd,**hd,**gd,**{'h_'+k:fd[k] for k in ('F','FX','FE','FJP','FJA','St','Si','W','phi','phase')});led.update(qlocal=ql,Clocal=Cl,slocal=sl,cloudFinalDiag=df)
 return q,C,s,led,dict(local=np.max(abs(res),axis=0),interfaces=[vd['localE'],*he,*ge,fd['localE'],fd['workProduct'],fd['localJ']],donor=fd['donor'],ac=fd['ac'],iterations=fd['iterations']),spect
