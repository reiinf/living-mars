"""Actual Q103 canonical dry inputs -> two-layer Q84 common hydrostatic pressure
coordinate + Q95 finite ground and composition-corrected spectral LW. Research.
"""
from pathlib import Path
import numpy as np,sys,json,importlib.util,hashlib,math,io,zipfile
P=Path(__file__).resolve().parent;D=P.parent
def load(n,f):
 s=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(s);sys.modules[n]=m;s.loader.exec_module(m);return m
q95=load('q109_q95',D/'Q-95/model.py');q84=q95.q84;q89=q95.q89;q83=q95.q83
q103=json.loads((D/'Q-103/results.json').read_text());q103snap=json.loads((D/'Q-103/snapshots.json').read_text())
G,CP,OM=q84.G,q84.CP,q84.OMEGA;CS,CD=q95.CS,q95.CD
orig=q95.layers_lw
m=q84.b.b.geo.Mesh(2,q84.RADIUS);a=m.area
sha=lambda b:hashlib.sha256(b).hexdigest()
def configure(r):
 # All actual implementations involved in Q84.step and Q73.geom resolve
 # these names to module globals; adjust this process only, not source files.
 R=float(r['Rd'])
 for mod in (q84,q84.b,q84.b.b,q95):mod.R=R
 xc=float(r['CO2MolFraction']);mm=float(r['meanMolarMass'])
 q95.layers_lw=lambda Ts,T,s:orig(Ts,T,s,xc=xc,mm=mm)
 return R,xc,mm
def setup(index,extra):
 r=q103['inputs'][index];R,xc,mm=configure(r)
 X=np.load(D/'Q-103'/r['archive']['name'],allow_pickle=False)
 ge=np.load(D/'Q-103'/q103['geometry']['name'],allow_pickle=False)
 assert np.array_equal(ge['xyz'],m.xyz) and np.array_equal(ge['area'],a)
 sig=X['sigma'];z=X['zEff'];T=np.full((m.n,2),r['T']);u=np.zeros((m.n,2,3))
 # Two admissible fixed, common upper-pressure interfaces from same exact
 # column stock. No observed vertical state claimed. A common absolute zi
 # gives one simple hydrostatic rest family; it is not the unique admissible
 # interface choice (verify.py tests a sloping fixed-local-ratio alternative).
 zi=float(z.max()+extra);Pi=r['referencePa']*math.exp(-G*zi/(R*r['T']))
 s=np.column_stack((sig-Pi/G,np.full(m.n,Pi/G)))
 if np.min(s)<=0:raise ValueError('interface must be above all terrain')
 B=q84.geom(s,T,u,z)
 assert np.max(abs(B['Pb']-G*sig))<1e-8 and np.max(abs(B['zi']-zi))<1e-8
 Ts=T[:,0].copy();Td=Ts.copy()
 return r,X,z,s,T,u,Ts,Td,zi
def arch(name,X):
 f=P/name
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(X.items()):
   v=np.asarray(v);assert np.all(np.isfinite(v))
   b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000
 with np.load(f,allow_pickle=False) as ff:assert all(ff[k].tobytes()==np.asarray(v).tobytes() for k,v in X.items())
 return dict(name=name,bytes=f.stat().st_size,sha256=sha(f.read_bytes()))
def run(index,extra,seconds=600.,dt=100.,mode='coupled',omega=OM):
 r,X,z,s,T,u,Ts,Td,zi=setup(index,extra)
 R,xc,mm=configure(r);s0=s.copy();T0=T.copy();u0=u.copy();Ts0=Ts.copy();Td0=Td.copy();q0=q84.geom(s,T,u,z)
 M0=a@s;E0=a@q0['E'];Eg0=float(a@(CS*Ts+CD*Td));J0=np.sum(a[:,None]*q84.Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble)
 escale=max(1.,abs(float(sum(E0))+Eg0));jscale=float(sum(M0))*m.radius*np.sqrt(R*280*CP/(CP-R));iscale=max(1.,abs(float(sum(E0))+Eg0+float(omega*sum(J0))))
 records=q83.forcing(seconds,dt,day=r['age']);acc={k:np.zeros(m.n) for k in ('ASR','OLR','incident','surfaceHeat','deepHeat','sourceWork','sensible','conductive','dynamicWork')};acc['layerHeat']=np.zeros_like(T);torque=np.zeros((2,2),np.longdouble);maxres=np.zeros(10)
 pr0=orig(Ts,T,s,xc=xc,mm=mm)[-1];pmin=pr0.min();pmax=pr0.max();initialLW=orig(Ts,T,s,xc=xc,mm=mm);defaultLW=orig(Ts,T,s)
 if mode not in ('coupled','off','heat-only'):raise ValueError('mode')
 history=[]
 for rec in records:
  h,t,*_=rec;T,Ts,Td,src,diag=q95.heat(s,T,u,z,Ts,Td,m,rec,enabled=mode!='off')
  for k,v in src.items():acc[k]+=v
  if mode!='off':pmin=min(pmin,diag['minPr']);pmax=max(pmax,diag['maxPr'])
  if mode!='heat-only':
   s,T,u,d=q84.step(s,T,u,z,m,h,omega);acc['dynamicWork']+=d['work'];torque+=d['torque']
  else:d=dict(local_E=0.,local_J=0.,donor=0.)
  # Guard final state too, not just opening optical state.
  pr=orig(Ts,T,s,xc=xc,mm=mm)[-1];pmin=min(pmin,float(pr.min()));pmax=max(pmax,float(pr.max()))
  q=q84.geom(s,T,u,z);M=a@s;E=a@q['E'];Eg=float(a@(CS*Ts+CD*Td));J=np.sum(a[:,None]*q84.Jdensity(m,s,u,omega),axis=0,dtype=np.longdouble);net=float(a@(acc['ASR']-acc['OLR']));W=float(a@(acc['sourceWork']+acc['dynamicWork']));he=a@acc['layerHeat'];de=sum(E-E0)+Eg-Eg0
  rr=[np.max(abs(M-M0)/M0),abs(de-net)/escale,np.max(abs(E-E0-he-np.array([-W,W])))/escale,abs(Eg-Eg0-a@(acc['surfaceHeat']+acc['deepHeat']))/escale,float(np.max(abs(J-J0-torque.sum(axis=0)))/jscale),float(abs(np.longdouble(de-net)+omega*(sum(J-J0)-sum(torque[0])))/iscale),diag['localE'],diag['groundE'],d['local_E'],d['local_J']];maxres=np.maximum(maxres,rr)
  history.append(dict(time=t+h/2,windRMS=[float(np.sqrt(a@np.sum(u[:,j]**2,axis=1)/a.sum())) for j in range(2)],Tmin=T.min(axis=0).tolist(),Tmax=T.max(axis=0).tolist(),TsRange=[float(Ts.min()),float(Ts.max())],netTOAJ=net))
 assert max(maxres[:6])<1e-11
 parity=None
 if mode=='off':
  # Actual Q84 run entry point, source-free, same original state.
  _,_,state=q84.run(m,z,s0,T0,u0,seconds,dt,omega)
  parity=float(np.max(abs(state-q84.state(s,T,u))))
  assert parity<1e-12 and np.array_equal(Ts,Ts0) and np.array_equal(Td,Td0)
 comp=X['massFraction'];spec0=s0[:,:,None]*comp;spec=s[:,:,None]*comp
 stocks=(a@s.sum(axis=1))*comp
 initialstock=(a@X['sigma'])*comp
 currentStockErr=float(np.max(abs(stocks-initialstock)/np.maximum(1,initialstock)))
 assert currentStockErr<1e-12
 result=dict(index=index,age=r['age'],extraHeightM=extra,mode=mode,seconds=seconds,dt=dt,R=R,xc=xc,mm=mm,
  canonicalStockRel=currentStockErr,PiPa=float(q0['Pi'][0]),ziM=zi,initialHRange=[float(q0['h'].min()),float(q0['h'].max())],
  initialUpperMassFrac=float(M0[1]/sum(M0)),initialLayerMassKg=M0.tolist(),initialLayerEnergyJ=E0.tolist(),initialGroundEnergyJ=Eg0,
  maxInitialPbDiscrepancyPa=float(np.max(abs(q0['Pb']-X['pressurePa']))),initialLWmean=[float(a@f/a.sum()) for f in (initialLW[2],initialLW[3])],
  initialDefaultLWmean=[float(a@f/a.sum()) for f in (defaultLW[2],defaultLW[3])],
  initialMidpressureRangeMbar=[float(pr0.min()),float(pr0.max())],allStageMidpressureRangeMbar=[float(pmin),float(pmax)],sourceOffParity=parity,
  finalLayerMassKg=M.tolist(),finalLayerEnergyJ=E.tolist(),finalGroundEnergyJ=Eg,torque=np.asarray(torque,float).tolist(),
  maxResidual=dict(zip(('mass','totalEnergy','layerEnergy','groundEnergy','layerJ','inertialEnergy','localSourceE','localGroundE','localDynamicE','localDynamicJ'),maxres.tolist())),
  finalInterfaceShiftM=[float((q['zi']-q0['zi']).min()),float((q['zi']-q0['zi']).max())],finalWindRMS=history[-1]['windRMS'],finalAirKminmax=[T.min(axis=0).tolist(),T.max(axis=0).tolist()],finalGroundKminmax=[float(Ts.min()),float(Ts.max())],history=history,
  flows={k:(a@v).tolist() for k,v in acc.items()},zeroWaterDiagnostic=True)
 arrays=dict(z=z,s0=s0,T0=T0,u0=u0,Ts0=Ts0,Td0=Td0,s=s,T=T,u=u,Ts=Ts,Td=Td,spec0=spec0,spec=spec,Pb0=q0['Pb'],Pi0=q0['Pi'],Pb=q['Pb'],Pi=q['Pi'],h0=q0['h'],h=q['h'],pr0=pr0,**acc)
 return result,arrays
def main():
 configs=[]
 for idx in [0,2,8]:
  configs += [(idx,5000.,600.,100.,'off'),(idx,5000.,600.,100.,'coupled'),(idx,15000.,600.,100.,'coupled')]
 configs += [(8,5000.,600.,50.,'coupled'),(8,5000.,600.,100.,'heat-only'),(6,11000.,217.,71.,'coupled')]
 rows=[]
 for j,c in enumerate(configs):
  r,X=run(*c);r['archive']=arch(f'case-{j}.npz',X);rows.append(r)
  print(j,r['age'],r['mode'],r['extraHeightM'],r['initialUpperMassFrac'],r['finalWindRMS'],flush=True)
 # Extremely high interface causes low-P optical guard and must reject rather than clamp.
 rejected=False
 try:run(0,60000.,100.,100.,'coupled')
 except ValueError as e:rejected=True;guard=str(e)
 assert rejected and 'pressure' in guard
 inputs=['Q-103/results.json','Q-103/snapshots.json','Q-103/geometry.npz','Q-103/input-0.npz','Q-103/input-2.npz','Q-103/input-6.npz','Q-103/input-8.npz','Q-84/experiment.py','Q-78/experiment.py','Q-73/experiment.py','Q-95/model.py','Q-89/model.py','Q-13/energy/opacity.json','Q-83/model.py','Q-11/energy/thermal.mjs']
 rr=dict(scope='Q103 canonical dry shadow; independent admissible hydrostatic vertical cuts, actual Q95/Q84 finite dry only; no IX',inputs={k:sha((D/k).read_bytes()) for k in inputs},modelSha=sha(Path(__file__).read_bytes()),rejectedGuard=guard,cases=rows)
 (P/'results.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
