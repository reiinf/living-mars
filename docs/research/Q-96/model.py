"""Q96 selected flat gradient-wind deviation plus actual Q95 two-layer spectral heat."""
from pathlib import Path
import sys,importlib.util,json,hashlib,io,zipfile,math
import numpy as np
P=Path(__file__).resolve().parent; D=P.parent
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q90=load('q96_q90',D/'Q-90/experiment.py');q95=load('q96_q95',D/'Q-95/model.py');q84=q90.b
G,R,CP,OMEGA=q84.G,q84.R,q84.CP,q84.OMEGA;CS,CD=q95.CS,q95.CD

def run(seconds=3600.,dt=100.,U=20.,Uref=None,solver='balanced',enabled=True,level=2,omega=OMEGA,day=300.):
 if not all(math.isfinite(x) for x in (seconds,dt,U,omega,day)) or seconds<=0 or dt<=0 or solver not in ('balanced','raw','source-only'):raise ValueError('finite bounded controls')
 if Uref is None:Uref=U
 m,z,s,T,u=q84.setup(level,False,U,omega=omega);a=m.area
 _,zr,sr,Tr,ur=q84.setup(level,False,Uref,omega=omega);ref=q90.make_reference(m,zr,sr,Tr,ur,omega) if solver=='balanced' else None
 Ts=T[:,0].copy();Td=Ts.copy();initial=dict(s0=s.copy(),T0=T.copy(),u0=u.copy(),Ts0=Ts.copy(),Td0=Td.copy());q=q84.geom(s,T,u,z);zi0=q['zi'];M=a@s;E=a@q['E'];Eg=float(a@(CS*Ts+CD*Td));J0=np.sum(a[:,None]*q84.Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);Jscale=float(sum(M))*m.radius*np.sqrt(R*280*CP/(CP-R));escale=max(1.,abs(float(sum(E))+Eg));iscale=max(1.,abs(float(sum(E))+Eg+float(omega*sum(J0))))
 acc={k:np.zeros(m.n) for k in ('ASR','OLR','incident','surfaceHeat','deepHeat','sourceWork','sensible','conductive','dynamicWork')};acc['layerHeat']=np.zeros_like(T);torque=np.zeros(2,np.longdouble);maxr=np.zeros(13);hist=[];pmin=math.inf;pmax=-math.inf
 rms=lambda v:[float(np.sqrt(a@np.sum(v[:,j]**2,axis=1)/sum(a))) for j in range(2)]
 for rec in q95.q83.forcing(seconds,dt,day):
  h,t,*_=rec;T,Ts,Td,src,diag=q95.heat(s,T,u,z,Ts,Td,m,rec,enabled);pmin=min(pmin,diag['minPr']);pmax=max(pmax,diag['maxPr'])
  for k,v in src.items():acc[k]+=v
  if solver=='balanced':
   s,T,u,d=q90.step(s,T,u,z,m,h,ref);it=d['torque'];assert abs(sum(it))<=1e-12*max(1.,np.max(abs(it)))
  elif solver=='raw':
   s,T,u,d=q84.step(s,T,u,z,m,h,omega);assert np.count_nonzero(d['torque'][0])==0;it=d['torque'][1]
  else:d=dict(work=np.zeros(m.n),local_E=0.,local_J=0.,local_mass=0.,donor=0.);it=np.zeros(2)
  torque+=it;acc['dynamicWork']+=d['work'];q=q84.geom(s,T,u,z);Me=a@s;Ee=a@q['E'];Ege=float(a@(CS*Ts+CD*Td));J=np.sum(a[:,None]*q84.Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);net=float(a@(acc['ASR']-acc['OLR']));w=float(a@(acc['sourceWork']+acc['dynamicWork']));he=a@acc['layerHeat'];de=sum(Ee-E)+Ege-Eg;ir=float(abs(np.longdouble(de-net)+omega*sum(J-J0))/iscale)
  rr=[np.max(abs(Me-M)/M),abs(de-net)/escale,np.max(abs(Ee-E-he-np.array([-w,w])))/escale,abs(Ege-Eg-a@(acc['surfaceHeat']+acc['deepHeat']))/escale,float(np.max(abs(J-J0-torque))/Jscale),float(abs(sum(J-J0))/Jscale),ir,diag['localE'],diag['groundE'],d['local_E'],d['local_J'],d['local_mass'],d['donor']];maxr=np.maximum(maxr,rr)
  hist.append(dict(time=t+h/2,windDriftRms=rms(u-initial['u0']),referenceDifferenceRms=rms(u-ur),maxDrift=float(np.max(np.linalg.norm(u-initial['u0'],axis=2))),meanLayerK=(a@T/sum(a)).tolist(),minAirK=T.min(axis=0).tolist(),maxAirK=T.max(axis=0).tolist(),surfaceMinK=float(Ts.min()),surfaceMaxK=float(Ts.max()),interfaceShift=[float(min(q['zi']-zi0)),float(max(q['zi']-zi0))],netTOAJ=net))
 if max(maxr[:7])>=1e-10:raise AssertionError(maxr)
 return dict(config=dict(seconds=seconds,dt=dt,U=U,Uref=Uref,solver=solver,enabled=enabled,level=level,omega=omega,day=day),initialMass=M.tolist(),initialEnergy=E.tolist(),initialGroundEnergy=Eg,initialJ=np.asarray(J0,float).tolist(),finalMass=Me.tolist(),finalEnergy=Ee.tolist(),finalGroundEnergy=Ege,finalJ=np.asarray(J,float).tolist(),interfaceTorque=np.asarray(torque,float).tolist(),angularScale=Jscale,maxResidual=dict(zip(('mass','totalEnergy','layerEnergy','groundEnergy','layerJ','globalJ','inertialEnergy','localSourceE','localGroundE','localDynamicE','localDynamicJ','localDynamicMass','donor'),maxr.tolist())),opacityMidpointMbar=[pmin,pmax],flows={k:(a@v).tolist() for k,v in acc.items()},history=hist,spatial=dict(**initial,s=s,T=T,u=u,Ts=Ts,Td=Td,z=z,**acc))

def sha(x):return hashlib.sha256(x).hexdigest()
def main():
 cfg=[('plus20_bal',{}),('plus20_raw',dict(solver='raw')),('minus20_bal',dict(U=-20.)),('minus20_raw',dict(U=-20.,solver='raw')),('rest_bal',dict(U=0.)),('rest_raw',dict(U=0.,solver='raw')),('plus20_noheat',dict(enabled=False)),('plus20_fine',dict(dt=50.)),('wrong_reference',dict(U=-10.,Uref=20.)),('plus20_sourceonly',dict(solver='source-only'))]
 result={};arrays={}
 for name,c in cfg:
  r=run(**c);X={k:np.asarray(v,dtype='<f8') for k,v in r.pop('spatial').items()};assert all(np.all(np.isfinite(v)) for v in X.values());arrays[name]=X;f=P/f'spatial-{name}.npz'
  with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
   for k,v in sorted(X.items()):
    b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
  with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(X) and all(ff[k].tobytes()==v.tobytes() for k,v in X.items())
  assert f.stat().st_size<=800000;r['spatial']={k:dict(shape=list(v.shape),sha256=sha(v.tobytes())) for k,v in X.items()};r['archive']=dict(name=f.name,size=f.stat().st_size,sha256=sha(f.read_bytes()));result[name]=r;print(name,r['history'][-1],r['maxResidual'],flush=True)
 assert result['plus20_noheat']['history'][-1]['maxDrift']<1e-7
 assert result['rest_bal']['history'][-1]['maxDrift']>1e-5 and result['plus20_sourceonly']['history'][-1]['maxDrift']==0
 assert result['wrong_reference']['history'][-1]['referenceDifferenceRms'][0]>15
 def diff(a,b):return {k:float(np.max(abs(arrays[a][k]-arrays[b][k]))) for k in ('s','T','u','Ts','Td')}
 sources=(D/'Q-90/experiment.py',D/'Q-84/experiment.py',D/'Q-95/model.py',D/'Q-89/model.py',D/'Q-83/model.py',D/'Q-13/energy/opacity.json',D/'Q-11/energy/thermal.mjs',Path(__file__))
 out=dict(scope='Actual Q95 dry spectral source then Q90 fixed flat reference deviation vs actual Q84; conditional no IX',sourceSha={str(f.relative_to(D)):sha(f.read_bytes()) for f in sources},cases=result,comparisons={name:diff(a,b) for name,a,b in [('rotatingBalancedVsRaw','plus20_bal','plus20_raw'),('oppositeBalancedVsRaw','minus20_bal','minus20_raw'),('restBalancedVsRaw','rest_bal','rest_raw'),('refine100_50','plus20_bal','plus20_fine'),('heatedVsNoheat','plus20_bal','plus20_noheat'),('coupledVsSourceOnly','plus20_bal','plus20_sourceonly')]})
 (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
