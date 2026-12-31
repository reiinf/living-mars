"""Q119 thin water-ice optical book on actual finite Q101/Q107 phase columns.
Conditional 4um/180K optical constants; reject opaque/cloud or gas out-of-domain.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile,subprocess,gzip
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q101=load('q119_q101',D/'Q-101/model.py');q89=q101.q89;col=q101.col;p=q101.p;g=p.g;SIG=q89.SIG;rho=917.;r=4e-6;K0=3/(4*rho*r)
# Hinson & Wilson 2004 table 1, fixed 4um compact sphere at 180K.
QSW=2.5;OMEGA=.98;ASYM=.8;QABS12=1.315
IR=[(5.,11.6,1.313,.484),(11.6,20.,1.691,.516),(20.,100.,.372,.437)]
MAX_TAU=.3;MAX_SLANT=1.;SOURCE=(D/'Q-11/energy/thermal.mjs').as_uri()
def ice(q):return np.asarray(q[:,5]-q[:,6]-q[:,7],float)
def opacity(q,active=True):
 I=ice(q)
 if np.any(~np.isfinite(I)) or np.min(I)<-1e-12 or np.any(q[:,7]>1e-12):raise ValueError('finite water-ice-only cloud; no liquid optics')
 I=np.maximum(0.,I);tau=K0*QSW*I
 if active and tau.sum()>MAX_TAU+1e-12:raise ValueError('thin-cloud optical depth guard; no partial hiding/cap of thick ice')
 return I,tau

def bands():
 # At Q89 band resolution, average optical efficiency by WN overlap, not by k-rank (not spectral point indexing).
 A=[]
 for b in q89.bands:
  lo,hi=b['lo'],b['hi'];val=0.
  for l,h,e,w in IR:val+=max(0.,min(hi,10000/l)-max(lo,10000/h))*e*(1-w)/(hi-lo)
  A.append(val)
 return np.array(A)
QA=bands();OUT=np.where(~np.isin(np.arange(len(q89.bands)),q89.idx))[0];GROUP=np.r_[q89.idx,OUT,-1];QABS=np.r_[QA[q89.idx],QA[OUT],0.]
def planck_full(T):
 # Preserve actual Q89 k group Planck weights; append all native other bands, final wholly clear residual.
 T=np.asarray(T,float);Bs=q89.planck_groups(T);i=np.minimum(499,np.floor(T).astype(int));f=T-i;outer=(SIG*T**4)[:,None]*(q89.FT[i]+f[:,None]*(q89.FT[i+1]-q89.FT[i]))[:,OUT];B=np.column_stack((Bs,outer));remaining=SIG*T**4-B.sum(1);assert remaining.min()>-1e-10
 return np.column_stack((B,np.maximum(0.,remaining)))
def gas_tau(T,q):
 s=q[:,0];W=q[:,5];D=s-W;V=q[:,6];T=np.asarray(T,float)
 if np.any(D<=0) or np.any(W/D>.01) or np.any((T<q89.TT[0])|(T>q89.TT[-1])):raise ValueError('actual Q101 trace dry optical limits')
 Pb=g*s.sum();Pi=g*s[1];mid=np.array([(Pb+Pi)/2,Pi/2])/100;xgas=q101.XC*p.R*D/(p.R*D+p.Rv*V);pr=mid*(xgas+(1-xgas)*.75)/(.95+.05*.75)
 if np.any((pr<q89.PP[0])|(pr>q89.PP[-1])):raise ValueError('gas table no extrapolation')
 it=np.clip(np.searchsorted(q89.TT,T)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pr)-1,0,len(q89.PP)-2);ft=(T-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pr/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];a=fp[:,None];K=q89.K;k0=K[it,ip]+a*(K[it,ip+1]-K[it,ip]);k1=K[it+1,ip]+a*(K[it+1,ip+1]-K[it+1,ip]);k=10**(k0+f*(k1-k0));N=q101.XC*D[:,None]/q101.MM*q89.NA/1e4
 return np.column_stack((N*k,np.zeros((2,len(OUT)+1)))),pr

def lw(Ts,T,q,active):
 I,tau=opacity(q,active);gt,pr=gas_tau(T,q);ct=K0*I[:,None]*QABS[None,:] if active else np.zeros_like(gt)
 # Isothermal co-located cloud and dry gas: optical *depths* add, not emissivities.
 # No LW scattering; omitted <0.1/5/100um thermal data clear, band-limited conditional sensitivity.
 a=-np.expm1(-1.66*(gt+ct));t=1-a;B=planck_full(np.r_[Ts,T]);e=.96;D2=np.zeros(len(QABS));D1=a[1]*B[2];D0=t[0]*D1+a[0]*B[1];U0=e*B[0]+(1-e)*D0;U1=t[0]*U0+a[0]*B[1];U2=t[1]*U1+a[1]*B[2];U=np.stack((U0,U1,U2));Dn=np.stack((D0,D1,D2));ground=float((D0-U0).sum());air=np.sum(U[:2]+Dn[1:]-U[1:]-Dn[:2],axis=1);olr=float(U2.sum());assert abs(ground+air.sum()+olr)<1e-10
 return ground,air,olr,dict(pr=pr,gt=gt,ct=ct,U=U,D=Dn,B=B,down=float(D0.sum()))

def sw(S,mu,alb,tau,active):
 tau=np.asarray(tau,float) if active else np.zeros(2)
 if not all(map(math.isfinite,(S,mu,alb))) or min(S,mu,alb)<0 or mu>1+1e-12 or alb>1 or (S>0 and mu<=0):raise ValueError('SW boundary')
 if S>0 and tau.sum()/mu>MAX_SLANT+1e-12:raise ValueError('thin slant guard; low sun outside closure')
 # Direct source split; positive diffuse, approximate single event per layer plus exact interlayer/surface reflected exchange.
 direct=np.zeros(3);direct[2]=S;upsrc=np.zeros(2);dnsrc=np.zeros(2);adir=np.zeros(2)
 if S>0:
  for j in (1,0):
   ext=direct[j+1]*(-math.expm1(-tau[j]/mu));direct[j]=direct[j+1]-ext;adir[j]=ext*(1-OMEGA);upsrc[j]=ext*OMEGA*(1-ASYM)/2;dnsrc[j]=ext*OMEGA*(1+ASYM)/2
 ext=-np.expm1(-1.66*tau);R=ext*OMEGA*(1-ASYM)/2;A=ext*(1-OMEGA);T=1-R-A
 # Unknown [D0,D1,D2,U0,U1,U2], D2=0, atmosphere top diffuse no external light.
 M=np.zeros((6,6));b=np.zeros(6);M[0,2]=1;M[1,0]=1;M[1,1]=-T[0];M[1,3]=-R[0];b[1]=dnsrc[0];M[2,1]=1;M[2,2]=-T[1];M[2,4]=-R[1];b[2]=dnsrc[1];M[3,3]=1;M[3,0]=-alb;b[3]=alb*direct[0];M[4,4]=1;M[4,3]=-T[0];M[4,1]=-R[0];b[4]=upsrc[0];M[5,5]=1;M[5,4]=-T[1];M[5,2]=-R[1];b[5]=upsrc[1];x=np.linalg.solve(M,b);D=x[:3];U=x[3:];absorbed=adir+A*(D[1:]+U[:2]);effective=(1-alb)*(D[0]+direct[0]);ref=U[2];assert min(x.min(),absorbed.min(),effective,ref)>=-1e-10 and abs(effective+absorbed.sum()+ref-S)<1e-10
 # Q101 background 8% split of noncloud-absorbed boundary term, not depth-resolved gaseous SW absorption.
 return float(effective),absorbed,float(ref),dict(direct=direct,D=D,U=U,adir=adir,diffuseR=R,diffuseA=A,diffuseT=T)

def flux(q,s,S,mu,alb,sw_active,lw_active):
 G=col.geometry(q,p);T=G['T'];Ts,Td,L=col.ground.surface_decode(s,p,q101.CS,q101.CD);Ts=float(Ts[0]);Td=float(Td[0]);I,tau=opacity(q,sw_active or lw_active)
 W=q[:,5];D=q[:,0]-W;frac=D/D.sum();groundLW,airLW,olr,LW=lw(Ts,T,q,lw_active);effective,cloudSW,ref,SW=sw(S,mu,alb,tau,sw_active);ASR=S-ref;groundSW=.92*effective;airSW=.08*effective*frac+cloudSW;H=q101.q95.SENS*(Ts-T[0]);C=q101.q95.COND*(Ts-Td);F=airSW+airLW;F[0]+=H;Fs=groundSW+groundLW-H-C;Fd=C;err=abs(F.sum()+Fs+Fd-ASR+olr);assert err<1e-10
 return dict(ASR=float(ASR),OLR=olr,groundSW=float(groundSW),airSW=airSW,cloudSW=cloudSW,groundLW=groundLW,airLW=airLW,reflection=ref,layerHeat=F,surfaceHeat=Fs,deepHeat=Fd,closure=err,T=T,Ts=Ts,Td=Td,tau=tau,ice=I,downLW=LW['down']),dict(**{'lw'+k:v for k,v in LW.items()},**{'sw'+k:v for k,v in SW.items()})
def heat(q,s,z,S,mu,alb,dt,*,sw_active,lw_active):
 # actual Q101 phase conservation and moving interface applied to full integrated radiation plus contact, no extra latent source.
 start=q101.book(q,s,z);F,ar=flux(q,s,S,mu,alb,sw_active,lw_active);r=q.copy();ss=s.copy();r[:,4]+=dt*F['layerHeat'];ss[0,1]+=dt*F['surfaceHeat'];ss[0,2]+=dt*F['deepHeat'];r,_=col.q55.project(r,p);col.ground.surface_decode(ss,p,q101.CS,q101.CD);led=col.account(q,r,p);d=q101.book(r,ss,z)-start;d[2]-=dt*(F['ASR']-F['OLR']);assert np.max(abs(d[:2]))<1e-8 and abs(d[2])<1e-3 and led['residual']<1e-5
 # Only report next step eligibility: no silent recapping if the next phase state no longer qualifies.
 return r,ss,F,ar,d,led

def forcing_at(t,h):
 js='import {orbit,OB,DAY} from '+json.dumps(SOURCE)+';const [t,h]=process.argv.slice(1).map(Number);let tm=t+h/2,o=orbit(300+tm/DAY);console.log(JSON.stringify([h,tm,o.ls,o.swNormal,OB]));'
 return json.loads(subprocess.check_output(['node','--input-type=module','-e',js,str(t),str(h)]))
def sample_paths():
 mesh,z,dry,T,bank,support,ids=q101.inputs();T=T.copy();T[:,1]=210.;lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 with np.load(D/'Q-107/lower_pressure.npz') as f:modern={int(j):(f['q0'][i].copy(),f['s0'][i:i+1].copy()) for i,j in enumerate(f['ids'])}
 cases=[];arrays={};targetTau=.15;target=targetTau/(K0*QSW)
 # No gas or cloud added to source. Actual original Q101 dynamics from same finite seed; Q107 lower-P initial archive followed by Q101 fixed-rate comparator, not a reconstruction of actual Q107 rates.
 for name,j,low,dt,maxSec in [('thick_night_85',85,False,300.,7200.),('thick_night_156',156,False,300.,7200.),('thick_day_257',257,False,300.,7200.),('thick_day_284',284,False,300.,7200.),('modernP_night120',120,True,137.,10800.),('modernP_day242',242,True,137.,10800.)]:
  q,s=modern[j] if low else q101.init(dry[j],T[j],bank[j],.5);q0=q.copy();s0=s.copy();before=q101.book(q,s,z[j]);records=q101.q83.forcing(maxSec,dt);t=0.;I0=ice(q).copy();net=0.
  for rec in records:
   h=rec[0];S=q101.q83.sun(mesh,rec)[j];qq,ss,f,res,err,pr=q101.step(q,s,z[j],h,S,alb[j]);I=ice(qq)[1]
   if not low and t+h==3600.:
    with np.load(D/'Q-101/spatial-case2.npz') as b:
     ii=int(np.where(ids==j)[0][0]);assert np.array_equal(qq,b['q'][ii]) and np.array_equal(ss,b['s'][ii:ii+1])
   if I<target and ice(q)[1]>target:
    # Time diagnostic within same actual clear-path substep, no mass adjustment, no modified temperature or source.
    lo=0.;hi=h;left=q.copy();ls=s.copy();Ileft=ice(q)[1];Iright=I;history=[]
    for _ in range(25):
     h0=(lo+hi)/2;rec0=forcing_at(t,h0);S0=q101.q83.sun(mesh,rec0)[j];r0,ss0,f0,res0,_,_=q101.step(q,s,z[j],h0,S0,alb[j]);i0=ice(r0)[1];history.append((h0,i0))
     if i0>target:lo=h0
     else:hi=h0
    assert abs(i0-target)<1e-7 and np.all(ice(r0)>=-1e-12);net+=f0['ASR']-f0['OLR'];b=q101.book(r0,ss0,z[j]);ledger=b-before;ledger[2]-=net;assert max(abs(ledger[:2]))<1e-8 and abs(ledger[2])<1e-3;tm=t+h0;record=forcing_at(tm,30.);S=q101.q83.sun(mesh,record)[j];mu=S/record[3];I,tau=opacity(r0,True);assert 0<tau.sum()<MAX_TAU and (S==0 or tau.sum()/mu<MAX_SLANT)
    G=col.geometry(r0,p);cases.append(dict(name=name,id=j,source='Q107 lower pressure archive initial state' if low else 'Q101 exact seed initial state',initialIce=I0.tolist(),openingInitialPressurePa=float(g*q0[:,0].sum()),openingIceKgM2=I.tolist(),tauSW=float(tau.sum()),tau12Abs=float(K0*QABS12*I.sum()),openingT=G['T'].tolist(),openingPbase=G['Pb'].tolist(),timeSec=tm,fractionalStep=h0,fullCross=[Ileft,Iright],fullStepSec=h,bracketStartSec=t,illuminanceS=float(S),mu=float(mu),albedo=float(alb[j]),z=float(z[j]),area=float(mesh.area[j]),historyLedger=ledger.tolist(),clearedFutureAfterFull=bool(Iright<1e-12)));arrays[name]=dict(q0=q0,s0=s0,q=r0,s=ss0,left=left,lefts=ls,right=qq,rights=ss,history=np.asarray(history),forcing=np.asarray(record));print('sample',name,tm,tau.sum(),S,flush=True);break
   q,s=qq,ss;t+=h;net+=f['ASR']-f['OLR']
  else:raise RuntimeError('No naturally eroding thin crossing '+name)
 return cases,arrays

def reject_archives():
 rows=[]
 for loc,keys in [('Q-101/spatial-case2.npz',['q0','q']),('Q-107/coarse_daytime.npz',['q0','q']),('Q-107/lower_pressure.npz',['q0','q']),('Q-108/cold_cloud-cells.npz',['initial_q','final_q'])]:
  with np.load(D/loc) as f:
   for k in keys:
    I=np.maximum(0.,f[k][...,5]-f[k][...,6]-f[k][...,7]);tau=K0*QSW*I.sum(axis=1);positive=tau[tau>1e-8];reject=0
    for q in f[k]:
     if K0*QSW*max(0.,ice(q).sum())>MAX_TAU:
      try:opacity(q,True)
      except ValueError:reject+=1
      else:raise AssertionError('thick case must fail closed')
    rows.append(dict(file=loc,field=k,cells=len(tau),positive=int(len(positive)),minPositiveTau=float(positive.min()) if len(positive) else None,maxTau=float(tau.max()),reject=reject))
 return rows

def data_scale():
 x=json.load(gzip.open(D/'Q-15/clouds/mcs.json.gz','rt'));v=np.array([p['tauIR11p9Published'] for p in x['eligibleProfiles']]);return dict(MCSFile=x['source'],MCSRawSHA=x['sourceSHA256'],MCSprofiles=len(v),MCSallQuantiles=np.quantile(v,[0,.1,.5,.9,1]).tolist(),MCSTropical=x['groups']['tropics_all']['allEligible']['tauPublishedP10MedianP90'],conditionalTauSWCap=MAX_TAU,capMassKgM2=MAX_TAU/(K0*QSW),capTau12Abs=MAX_TAU*QABS12/QSW,PhoenixIWCkgM2=.0019,PhoenixVisibleTauQ2R35um=3*2*.0019/(4*rho*35e-6),comparisonSameMass4umTauK0=K0*QSW*.0019)
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def save(name,ar):
 f=P/(name+'.npz');
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(ar.items()):
   x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000
 return dict(name=f.name,size=f.stat().st_size,sha256=sha(f))
def jsonify(d):return {k:np.asarray(v).tolist() for k,v in d.items()}
def main():
 cases,arrays=sample_paths();results=[]
 for c in cases:
  name=c['name'];X=arrays[name];q=X['q'];s=X['s'];z=c['z'];S=c['illuminanceS'];mu=c['mu'];alb=c['albedo'];Y=X.copy();out={}
  for config,sa,la in [('clear',False,False),('sw_only',True,False),('lw_only',False,True),('both',True,True)]:
   r0,s0,F,ar,ledger,led=heat(q,s,z,S,mu,alb,30.,sw_active=sa,lw_active=la);Y.update({config+'_'+k:v for k,v in dict(q=r0,s=s0,ledger=ledger,**ar,**F).items()});G=col.geometry(r0,p);out[config]=dict(**jsonify(F),endT=G['T'].tolist(),endIce=ice(r0).tolist(),endSurfaceT=float(col.ground.surface_decode(s0,p,q101.CS,q101.CD)[0][0]),ledger=ledger.tolist(),interface=led)
   if config=='clear':
    qr,sr,fr,err,pr=q101.radiation(q,s,30.,S,alb);assert np.max(abs(qr-r0))<1e-6 and np.max(abs(sr-s0))<1e-6;out[config]['Q101clearMaxStateDifference']=float(max(np.max(abs(qr-r0)),np.max(abs(sr-s0))))
  # Independent half duration source re-evaluation conditional only if intermediate mass still qualifies.
  qh=q.copy();sh=s.copy();net=0.;half=[]
  for i in range(2):
   qh,sh,F,ar,res,led=heat(qh,sh,z,S,mu,alb,15.,sw_active=True,lw_active=True);half.append(F);net+=15*(F['ASR']-F['OLR'])
  b0=q101.book(q,s,z);bh=q101.book(qh,sh,z)-b0;bh[2]-=net;assert max(abs(bh[:2]))<1e-8 and abs(bh[2])<1e-3;Y.update(half_q=qh,half_s=sh,half_ledger=bh,half_fluxes=np.asarray([[a['ASR'],a['OLR']] for a in half]));c['half']=dict(endT=col.geometry(qh,p)['T'].tolist(),endIce=ice(qh).tolist(),endSurfaceT=float(col.ground.surface_decode(sh,p,q101.CS,q101.CD)[0][0]),ledger=bh.tolist());c['controls']=out;c['archive']=save(name,Y);results.append(c);(P/'partial.json').write_text(json.dumps(results,indent=2,allow_nan=False));print('heat',name,out['clear']['surfaceHeat'],out['both']['surfaceHeat'],out['both']['OLR']-out['clear']['OLR'],flush=True)
 out=dict(scope='Bounded frozen 180K 4um sphere optical sensitivity coupled to actual finite Q101/Q107 pressure columns; no dense-cloud/gas calibration or IX',cases=results,rejectedArchives=reject_archives(),observationalScale=data_scale(),optics=dict(radiusM=r,rho=rho,Qsw=QSW,omegaSW=OMEGA,asymSW=ASYM,Qabs12=QABS12,IR=IR,guardTau=MAX_TAU,guardSlant=MAX_SLANT),sourceSha={str(f.relative_to(D)):sha(f) for f in [D/'Q-101/model.py',D/'Q-101/spatial-case2.npz',D/'Q-107/model.py',D/'Q-107/lower_pressure.npz',D/'Q-108/cold_cloud-cells.npz',D/'Q-15/clouds/mcs.json.gz',D/'Q-89/model.py',D/'Q-13/energy/opacity.json',Path(__file__)]});(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
