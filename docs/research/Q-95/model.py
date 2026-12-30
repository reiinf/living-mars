"""Q95 actual Q84 rotating two dry layers with Q89/Q13 spectral LW, finite ground."""
from pathlib import Path
import sys,importlib.util,json,hashlib,math,io,zipfile
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q84=load('q95_q84',D/'Q-84/experiment.py');q89=load('q95_q89',D/'Q-89/model.py');q83=q89.q83
G,R,CP,OMEGA=q84.G,q84.R,q84.CP,q84.OMEGA;CS=q83.base.CS;CD=q83.base.CD;SENS=q83.base.SENS;COND=q83.base.COND

def layers_lw(Ts,T,s,xc=q83.XCO2,mm=q89.MM,eps=.96):
 Ts,T,s=(np.asarray(a,float) for a in (Ts,T,s));n=len(Ts)
 if T.shape!=(n,2) or s.shape!=(n,2) or not all(np.all(np.isfinite(a)) for a in (Ts,T,s)) or np.any(s<=0) or np.any((Ts<1)|(Ts>500)) or np.any((T<q89.TT[0])|(T>q89.TT[-1])) or not 0<=xc<=1 or not .01<=mm<=.1 or not .01<=eps<=1:raise ValueError('finite dry spectral domain')
 Pb=G*s.sum(axis=1);Pi=G*s[:,1];pr=np.column_stack(((Pb+Pi)/2,Pi/2))/100*(xc+(1-xc)*.75)/(.95+.05*.75)
 if np.any((pr<q89.PP[0])|(pr>q89.PP[-1])):raise ValueError('Q13 spectral layer pressure midpoint out of bounds')
 tf=T.ravel();pf=pr.ravel();it=np.clip(np.searchsorted(q89.TT,tf)-1,0,len(q89.TT)-2);ip=np.clip(np.searchsorted(q89.PP,pf)-1,0,len(q89.PP)-2);ft=(tf-q89.TT[it])/(q89.TT[it+1]-q89.TT[it]);fp=np.log(pf/q89.PP[ip])/np.log(q89.PP[ip+1]/q89.PP[ip]);f=ft[:,None];g=fp[:,None];K=q89.K;a0=K[it,ip]+g*(K[it,ip+1]-K[it,ip]);a1=K[it+1,ip]+g*(K[it+1,ip+1]-K[it+1,ip]);k=10**(a0+f*(a1-a0));N=xc*s.ravel()[:,None]/mm*q89.NA/1e4
 absorp=(-np.expm1(-1.66*N*k)).reshape(n,2,-1);al,au=absorp[:,0],absorp[:,1];Bs=q89.planck_groups(Ts);Ba=q89.planck_groups(tf).reshape(n,2,-1);Bl,Bu=Ba[:,0],Ba[:,1]
 Di=au*Bu;Ds=al*Bl+(1-al)*Di;Us=eps*Bs+(1-eps)*Ds;Ui=(1-al)*Us+al*Bl;Utop=(1-au)*Ui+au*Bu
 down=Ds.sum(axis=1);up=eps*q89.SIG*Ts**4+(1-eps)*down;surf=down-up;low=(Us+Di-Ui-Ds).sum(axis=1);upper=(Ui-Utop-Di).sum(axis=1);olr=Utop.sum(axis=1)+eps*(q89.SIG*Ts**4-Bs.sum(axis=1));air=np.column_stack((low,upper));assert np.max(abs(surf+air.sum(axis=1)+olr))<1e-10
 return surf,air,olr,down,up,pr

def heat(s,T,u,z,Ts,Td,m,record,enabled=True):
 h=record[0];old=q84.geom(s,T,u,z);S=q83.sun(m,record);n=m.n;lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 if enabled:
  sf,af,olr,dn,up,pr=layers_lw(Ts,T,s);ASR=(1-alb)*S;frac=s/s.sum(axis=1)[:,None];H=SENS*(Ts-T[:,0]);C=COND*(Ts-Td);F=h*(.08*ASR[:,None]*frac+af);F[:,0]+=h*H;Fsurf=h*(.92*ASR+sf-H-C);Fdeep=h*C;Tn=T+F/(CP*s);Tsn=Ts+Fsurf/CS;Tdn=Td+Fdeep/CD
 else:
  ASR=olr=H=C=np.zeros(n);F=np.zeros_like(T);Fsurf=Fdeep=np.zeros(n);Tn=T.copy();Tsn=Ts.copy();Tdn=Td.copy();pr=np.zeros_like(T)
 new=q84.geom(s,Tn,u,z);W=old['Pi']*(new['h']-old['h']);res=new['E']-old['E']-F-np.column_stack((-W,W));gres=CS*(Tsn-Ts)+CD*(Tdn-Td)-Fsurf-Fdeep;toa=F.sum(axis=1)+Fsurf+Fdeep-h*(ASR-olr)
 if np.any((Tsn<80)|(Tsn>400)|(Tdn<80)|(Tdn>400)):raise ValueError('finite ground thermal domain')
 assert np.max(abs(toa))<1e-6 and np.max(abs(res))<1e-5 and np.max(abs(gres))<1e-6
 return Tn,Tsn,Tdn,dict(ASR=h*ASR,OLR=h*olr,incident=h*S,layerHeat=F,surfaceHeat=Fsurf,deepHeat=Fdeep,sourceWork=W,sensible=h*H,conductive=h*C),dict(localE=float(np.max(abs(res))),groundE=float(np.max(abs(gres))),TOA=float(np.max(abs(toa))),minPr=float(pr.min()),maxPr=float(pr.max()))

def run(seconds=10800.,dt=100.,enabled=True,level=2,terrain=True,omega=OMEGA):
 if not all(math.isfinite(x) for x in (seconds,dt,omega)) or seconds<=0 or dt<=0:raise ValueError('finite controls')
 m,z,s,T,u=q84.setup(level,terrain,omega=omega);a=m.area;Ts=T[:,0].copy();Td=Ts.copy();s0=s.copy();T0=T.copy();u0=u.copy();Ts0=Ts.copy();Td0=Td.copy();q=q84.geom(s,T,u,z);zi0=q['zi'];M=a@s;E=a@q['E'];Eg=float(a@(CS*Ts+CD*Td));J0=np.sum(a[:,None]*q84.Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);scaleJ=float(sum(M))*m.radius*np.sqrt(R*280*CP/(CP-R));escale=max(1.,abs(float(sum(E))+Eg));iscale=max(1.,abs(float(sum(E))+Eg+float(omega*sum(J0))))
 records=q83.forcing(seconds,dt);acc={k:np.zeros(m.n) for k in ('ASR','OLR','incident','surfaceHeat','deepHeat','sourceWork','sensible','conductive','dynamicWork')};acc['layerHeat']=np.zeros_like(T);torque=np.zeros((2,2),np.longdouble);maxr=np.zeros(10);hist=[];pmin=math.inf;pmax=-math.inf
 for record in records:
  h,t,*_=record;T,Ts,Td,src,diag=heat(s,T,u,z,Ts,Td,m,record,enabled);pmin=min(pmin,diag['minPr']);pmax=max(pmax,diag['maxPr'])
  for k,v in src.items():acc[k]+=v
  s,T,u,d=q84.step(s,T,u,z,m,h,omega);acc['dynamicWork']+=d['work'];torque+=d['torque'];q=q84.geom(s,T,u,z);Me=a@s;Ee=a@q['E'];Ege=float(a@(CS*Ts+CD*Td));J=np.sum(a[:,None]*q84.Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);net=float(a@(acc['ASR']-acc['OLR']));w=float(a@(acc['sourceWork']+acc['dynamicWork']));he=a@acc['layerHeat'];de=sum(Ee-E)+Ege-Eg;ir=float(abs(np.longdouble(de-net)+omega*(sum(J-J0)-sum(torque[0])))/iscale)
  r=[np.max(abs(Me-M)/M),abs(de-net)/escale,np.max(abs(Ee-E-he-np.array([-w,w])))/escale,abs(Ege-Eg-a@(acc['surfaceHeat']+acc['deepHeat']))/escale,float(np.max(abs(J-J0-torque.sum(axis=0)))/scaleJ),ir,diag['localE'],diag['groundE'],d['local_E'],d['local_J']];maxr=np.maximum(maxr,r)
  hist.append(dict(time=t+h/2,rmsWind=[float(np.sqrt(a@np.sum(u[:,j]**2,axis=1)/sum(a))) for j in range(2)],minAirK=T.min(axis=0).tolist(),maxAirK=T.max(axis=0).tolist(),surfaceMinK=float(Ts.min()),surfaceMaxK=float(Ts.max()),interfaceShift=[float(min(q['zi']-zi0)),float(max(q['zi']-zi0))],netTOAJ=net))
 assert max(maxr[:6])<1e-10
 return dict(config=dict(seconds=seconds,dt=dt,enabled=enabled,level=level,terrain=terrain,omega=omega),initialMass=M.tolist(),initialEnergy=E.tolist(),initialGroundEnergy=Eg,initialJ=np.asarray(J0,float).tolist(),finalMass=Me.tolist(),finalEnergy=Ee.tolist(),finalGroundEnergy=Ege,finalJ=np.asarray(J,float).tolist(),torque=np.asarray(torque,float).tolist(),inertialTerrainWork=float(omega*sum(torque[0])),maxResidual=dict(zip(('mass','totalEnergy','layerEnergy','groundEnergy','layerJ','inertialEnergy','localSourceE','localGroundE','localDynamicE','localDynamicJ'),maxr.tolist())),opacityMidpointMbar=[pmin,pmax],flows={k:(a@v).tolist() for k,v in acc.items()},history=hist,spatial={k:v.tolist() for k,v in dict(s0=s0,T0=T0,u0=u0,Ts0=Ts0,Td0=Td0,s=s,T=T,u=u,Ts=Ts,Td=Td,z=z,**acc).items()})

def sha(x):return hashlib.sha256(x).hexdigest()
def main():
 configs=[dict(enabled=False),dict(),dict(dt=50.)];ck=P/'.checkpoints';ck.mkdir(exist_ok=True);results=[]
 for j,cfg in enumerate(configs):
  file=ck/f'case{j}.json';identity=dict(cfg=cfg,modelSha=sha(Path(__file__).read_bytes()))
  if file.exists():saved=json.loads(file.read_text());assert saved['identity']==identity;r=saved['result']
  else:
   r=run(**cfg);temp=file.with_suffix('.tmp');temp.write_text(json.dumps(dict(identity=identity,result=r),allow_nan=False));temp.replace(file)
  X={k:np.asarray(v,dtype='<f8') for k,v in r['spatial'].items()};assert all(np.all(np.isfinite(v)) for v in X.values());f=P/f'spatial-case{j}.npz'
  with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
   for k,v in sorted(X.items()):
    b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
  with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(X) and all(ff[k].tobytes()==v.tobytes() for k,v in X.items())
  assert f.stat().st_size<=800000;r['spatial']={k:dict(shape=list(v.shape),sha256=sha(v.tobytes())) for k,v in X.items()};r['archive']=dict(name=f.name,size=f.stat().st_size,sha256=sha(f.read_bytes()));results.append(r);print(j,r['history'][-1],r['maxResidual'],flush=True)
 inputs={str(q.relative_to(D)):sha(q.read_bytes()) for q in (D/'Q-84/experiment.py',D/'Q-78/experiment.py',D/'Q-73/experiment.py',D/'Q-89/model.py',D/'Q-89/benchmark.json',D/'Q-83/model.py',D/'Q-13/energy/non-gray.mjs',D/'Q-13/energy/opacity.json',D/'Q-59/terrain-320.npz',D/'Q-11/energy/thermal.mjs')};(P/'results.json').write_text(json.dumps(dict(scope='Q84/Q89 dry two-layer thermal radiation sensitivity, no IX',modelSha=sha(Path(__file__).read_bytes()),sourceSha=inputs,cases=results),indent=2,allow_nan=False))
if __name__=='__main__':main()
