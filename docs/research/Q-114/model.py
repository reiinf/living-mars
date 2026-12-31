"""Q114 actual Q108 + Q107 finite vertical closures + Q101/Q95 heat/ground.
One common moving two-layer pressure-coordinate q8, no reset, no IX.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile,time
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent

def load(name,path):
    s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q108=load('q114_q108',D/'Q-108/model.py');q107=load('q114_q107',D/'Q-107/model.py');q101=q108.q101;q95=q101.q95;q84=q108.q84;col=q101.col;th=col.th;p=q108.p
G,R,CP,OMEGA=q108.G,q108.R,q108.CP,q108.OMEGA;CS,CD=q101.CS,q101.CD
ground=col.ground

def book(q,s,z,m,omega,p0=p):
    q,a=q108.geometry(q,z,p0);j=q84.Jdensity(m,a['s'],a['u'],omega)
    jg=omega*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*s[:,0]+s[:,3]
    energy=a['E'].sum(axis=1)+s[:,1]+s[:,2]+G*z*s[:,0]
    D=(q[:,:,0]-q[:,:,5]).sum(axis=1);W=q[:,:,5].sum(axis=1)+s[:,0]
    return q,a,np.column_stack((D,W,energy,j.sum(axis=1)+jg)),j,jg

def account(q,r,z,m,omega,p0=p):
    """Finite layer E ledger of local operators, exact entire pressure product."""
    q,a=q108.geometry(q,z,p0);r,b=q108.geometry(r,z,p0)
    w=.5*(a['Pi']+b['Pi'])*(b['h']-a['h']);phi=.5*(a['h']+b['h'])*(b['Pi']-a['Pi']);dh=r[:,:,4]-q[:,:,4];ds=r[:,:,0]-q[:,:,0]
    dE=b['E']-a['E'];expected=dh+G*z[:,None]*ds+np.column_stack((-w-phi,w+phi))
    residual=np.max(abs(dE-expected),axis=1);product=abs(b['Pi']*b['h']-a['Pi']*a['h']-w-phi)
    if np.max(residual)>4e-6 or np.max(product)>2e-6:raise ArithmeticError('local moving pressure-work ledger')
    j0=q84.Jdensity(m,a['s'],a['u'],omega);j1=q84.Jdensity(m,b['s'],b['u'],omega)
    return dict(work=w,phi=phi,dE=dE,dq=r-q,dJ=j1-j0,error=residual,product=product)

def geometry_factors(a):
    """Moving common layers, Q107 mass_factors analytical centroid extension."""
    sig=a['s'];hs=a['PiInt']/(G*sig);pb=a['Pb'];pi=a['Pi'];log=np.log(pb/pi)
    lowerMean=hs[:,0]*(1-pi/(pb-pi)*log);dist=np.column_stack((a['h']-lowerMean,hs[:,1]));rho=pi[:,None]/(G*hs)
    if np.any(dist<=0) or np.any(rho<=0):raise ValueError('positive common mixing geometry')
    conduct=1/np.sum(dist/rho,axis=1);factors=np.column_stack((pb/(G*hs[:,0]*sig[:,0]),pi/(G*hs[:,1]*sig[:,1])))
    return conduct,factors,dist,hs

def vertical_mix(q,z,m,dt,K,omega,p0=p):
    if not np.isfinite(K) or K<0:raise ValueError('finite nonnegative mixing K')
    q,a=q108.geometry(q,z,p0);s=a['s'];cf,_,dist,hs=geometry_factors(a);cond=K*cf;relax=cond*(1/s[:,0]+1/s[:,1]);f=(s[:,0]*s[:,1]/s.sum(axis=1))*(-np.expm1(-relax*dt))
    if K==0:
        out=q.copy();diff=np.zeros((m.n,8))
    else:
        diff=q[:,0]*(f/s[:,0])[:,None]-q[:,1]*(f/s[:,1])[:,None];diff[:,0]=0.
        out=q.copy();out[:,0]-=diff;out[:,1]+=diff;out,_=q108.geometry(out,z,p0)
    if np.any(f<0) or np.any(f>=np.min(s,axis=1)):raise ArithmeticError('finite equal parcel mixing')
    led=account(q,out,z,m,omega,p0);err=np.max(abs((out-q)[:,:,:6].sum(axis=1)))
    if err>2e-6:raise ArithmeticError('internal equal parcel ledger')
    return out,led,dict(mixMass=f,mixPacket=diff,mixConductance=cond,mixRelax=relax,mixGeometry=cf)

def drag_rate(a,j,r,active):
    _,fac,_,_=geometry_factors(a);Pbase=a['Pi'] if j==1 else a['Pb'];rate=np.zeros(len(active));vel=rate.copy();Kn=rate.copy();Re=rate.copy()
    for i in np.flatnonzero(active):
        d=q107.drag(float(a['T'][i,j]),float(Pbase[i]),r);vel[i]=d['v'];Kn[i]=d['Kn'];Re[i]=d['Re'];rate[i]=vel[i]*fac[i,j]
    return rate,vel,Kn,Re

def vertical_fall(q,z,m,dt,r,omega,enabled,p0=p):
    q,a=q108.geometry(q,z,p0);sig=a['s'];I=q108.constituent(q)[:,:,2];L=q[:,:,7]
    if np.any(L[:,1]>1e-12):raise ValueError('Q107 upper liquid settling unsupported')
    active=(I[:,1]>0)&enabled;rate,v,kn,re=drag_rate(a,1,r,active);f=I[:,1]*(-np.expm1(-rate*dt));packet=np.zeros((m.n,8));packet[:,0]=f;packet[:,5]=f
    packet[:,1:4]=f[:,None]*a['u'][:,1];positive=f>0
    packet[positive,4]=f[positive]*(th.phase_enthalpy(a['T'][positive,1],'ice',p0)+.5*np.sum(a['u'][positive,1]**2,axis=1))
    out=q.copy();out[:,0]+=packet;out[:,1]-=packet;out,_=q108.geometry(out,z,p0);led=account(q,out,z,m,omega,p0)
    if np.any(f>I[:,1]) or np.max(abs((out-q)[:,:,:6].sum(axis=1)))>2e-6:raise ArithmeticError('finite fall parcel ledger')
    return out,led,dict(fallMass=f,fallPacket=packet,fallRate=rate,fallV=v,fallKn=kn,fallRe=re)

def spectral(q,a,Ts,p0=p):
    # Use actual Q95 dry vector path and actual Q101 per-wet-column path.
    if np.any(q[:,:,5]/(q[:,:,0]-q[:,:,5])>.01):raise ValueError('trace Q101 dry-opacity limit 1%')
    dry=~np.any(q[:,:,5]>0,axis=1);sf=np.zeros(len(q));af=np.zeros((len(q),2));olr=sf.copy();pr=af.copy()
    if np.any(dry):sf[dry],af[dry],olr[dry],_,_,pr[dry]=q95.layers_lw(Ts[dry],a['T'][dry],a['s'][dry])
    for i in np.flatnonzero(~dry):sf[i],af[i],olr[i],pr[i]=q101.moist_lw(float(Ts[i]),a['T'][i],q[i])
    return sf,af,olr,pr

def heat(q,s,z,m,record,omega,enabled,p0=p):
    q,a=q108.geometry(q,z,p0);dt=record[0];Ts,Td,L=ground.surface_decode(s,p0,CS,CD);S=q101.q83.sun(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
    if enabled:
        sr,ar,olr,pr=spectral(q,a,Ts,p0);ASR=(1-alb)*S;frac=q[:,:,0]-q[:,:,5];frac=frac/frac.sum(axis=1)[:,None];H=q95.SENS*(Ts-a['T'][:,0]);C=q95.COND*(Ts-Td);F=dt*(.08*ASR[:,None]*frac+ar);F[:,0]+=dt*H;Fs=dt*(.92*ASR+sr-H-C);Fd=dt*C
    else:ASR=olr=H=C=np.zeros(m.n);F=np.zeros((m.n,2));Fs=Fd=np.zeros(m.n);pr=np.zeros_like(F)
    out=q.copy();ss=s.copy();out[:,:,4]+=F;ss[:,1]+=Fs;ss[:,2]+=Fd;out,_=q108.geometry(out,z,p0);ground.surface_decode(ss,p0,CS,CD);led=account(q,out,z,m,omega,p0)
    err=F.sum(axis=1)+Fs+Fd-dt*(ASR-olr)
    if np.max(abs(err))>1e-6:raise ArithmeticError('actual TOA source book')
    return out,ss,led,dict(layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,ASR=dt*ASR,OLR=dt*olr,incident=dt*S,sensible=dt*H,conductive=dt*C,spectralPressure=pr)

def ground_exchange(q,s,z,m,dt,k,r,settle,omega,p0=p):
    if not np.isfinite(k) or k<0:raise ValueError('finite surface exchange')
    q,a=q108.geometry(q,z,p0);I=q108.constituent(q)[:,:,2];L=q[:,:,7]
    if np.any(L[:,0]>1e-12):raise ValueError('Q107 lower liquid settling unsupported')
    active=(I[:,0]>0)&settle;rate,v,kn,re=drag_rate(a,0,r,active);out=q.copy();ss=s.copy();flow={k:np.zeros(m.n) for k in ('ice_settled','liquid_settled','deposited','evaporated','condensate_energy','vapour_energy','grant')}
    # Real Q45 finite ground transfer supports moving q, unlike Q101 static
    # geometry adapter. Actual cell radius/xyz and lower overburden are used.
    # Cells with neither atmospheric water nor ground water have identically
    # zero exchange (and settling disabled cells skip exact inert path).
    transfer=active|((k>0)&((q[:,0,5]>0)|(s[:,0]>0)))
    for i in np.flatnonzero(transfer):
        pp=col.q55.layer_params(q[i],p0)[0];mi=SimpleNamespace(n=1,xyz=m.xyz[i:i+1],area=m.area[i:i+1],radius=m.radius)
        nxt,sg,fg=ground.exchange(q[i,:1],s[i:i+1],mi,pp,dt,CS,CD,k,rate[i]);out[i,0]=nxt[0];ss[i]=sg[0]
        for name in flow:flow[name][i]=fg[name][0]
    out,_=q108.geometry(out,z,p0);led=account(q,out,z,m,omega,p0)
    if np.any(flow['liquid_settled']>0):raise ValueError('liquid settling unsupported')
    old=q[:,:,0]-q[:,:,5];new=out[:,:,0]-out[:,:,5]
    mass=(out[:,:,5]-q[:,:,5]).sum(axis=1)+ss[:,0]-s[:,0];energy=(out[:,:,4]-q[:,:,4]).sum(axis=1)+(ss[:,1:3]-s[:,1:3]).sum(axis=1)
    lost=(q[:,:,1:4]-out[:,:,1:4]).sum(axis=1);torque=m.radius*np.cross(m.xyz,lost)[:,2];errJ=ss[:,3]-s[:,3]-torque
    if max(np.max(abs(old-new)),np.max(abs(mass)))>1e-8 or np.max(abs(energy))>1e-5 or np.max(abs(errJ))>max(1e-7,64*np.finfo(float).eps*m.radius*np.max(abs(q[:,:,1:4]))):raise ArithmeticError('ground finite mass/KE/angular ledger')
    return out,ss,led,dict(**flow,groundAngular=ss[:,3]-s[:,3],groundMomentum=lost,settleRate=rate,settleV=v,settleKn=kn,settleRe=re,groundActive=transfer.astype(float))

def step(q,s,z,m,record,omega=OMEGA,*,K=1000.,r=3e-6,k=3e-7,radiation=True,fall=True,settle=True,horizontal=True,p0=p):
    dt=record[0]
    if not np.isfinite(dt) or dt<=0 or not np.isfinite(omega) or abs(omega)>.001:raise ValueError('finite positive step/omega')
    if not np.isfinite(r) or not .1e-6<=r<=35e-6:raise ValueError('Q107 radius domain')
    q,a,B0,J0,jg0=book(q,s,z,m,omega,p0);q0=q.copy();s0=s.copy()
    q,mix,ff=vertical_mix(q,z,m,dt,K,omega,p0)
    q,fallled,fl=vertical_fall(q,z,m,dt,r,omega,fall,p0)
    q,s,rad,fr=heat(q,s,z,m,record,omega,radiation,p0)
    q,s,gr,fg=ground_exchange(q,s,z,m,dt,k,r,settle,omega,p0)
    q,a,Blocal,Jlocal,jglocal=book(q,s,z,m,omega,p0)
    loc=Blocal-B0;loc[:,2]-=fr['ASR']-fr['OLR']
    if np.max(abs(loc[:,:2]))>1e-8 or np.max(abs(loc[:,2]))>3e-5 or np.max(abs(loc[:,3]))>1e-2:raise ArithmeticError('full local column and surface budget')
    qlocal=q.copy()
    if horizontal:q,d=q108.step(q,z,m,dt,omega,p0=p0)
    else:
        n=m.n;e=len(m.l);z2=np.zeros((e,2));d=dict(F=z2,FE=z2,Fspecies=np.zeros((e,2,4)),FJP=z2,FJA=z2,St=z2,Si=z2,work=np.zeros(n),phi=np.zeros(n),phase_delta=np.zeros((n,2,4)),local_E=0.,local_J=0.,work_product=0.,species_representation=0.,donor=np.zeros(5),acoustic=0.,multi=0,multiDonor=0,supersatPa=0.,cloudSaturationRelative=0.)
    q,a,B1,J1,jg1=book(q,s,z,m,omega,p0)
    if np.any(q[:,:,5]/(q[:,:,0]-q[:,:,5])>.01):raise ValueError('trace Q101 spectral model limit at end')
    if np.any(q[:,:,7]>1e-12):raise ValueError('atmosphere liquid not supported by Q107 settling closure')
    fr.update(**ff,**fl,**fg)
    led={key+'_'+kk:v for key,ld in [('mix',mix),('fall',fallled),('rad',rad),('ground',gr)] for kk,v in ld.items()}
    led.update(**{'h_'+key:d[key] for key in ('F','FE','Fspecies','FJP','FJA','St','Si','work','phi','phase_delta')},**fr)
    return q,s,led,dict(localResidual=np.max(abs(loc),axis=0),horizontalResidual=[d['local_E'],d['local_J'],d['work_product'],d['species_representation'],d['supersatPa'],d['cloudSaturationRelative']],maxDonor=d['donor'],maxAcoustic=d['acoustic'],multi=d['multiDonor'],qlocal=qlocal)
