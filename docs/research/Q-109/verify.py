"""Independent archived budgets and original Q13 Node two-layer optics.
Only uses Q109.setup for external actual Q84 negative control, not audit algebra.
"""
import json, hashlib, subprocess, numpy as np
from pathlib import Path
import model as model
P=Path(__file__).resolve().parent;D=P.parent
J=json.loads((P/'results.json').read_text());prev=json.loads((D/'Q-103/results.json').read_text())
ld=np.longdouble
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
count=0;worst={}
def check(ok):
 global count
 count+=1
 if not np.all(ok):raise AssertionError(f'check {count}')
def err(key,a,b,tol,denom=1.):
 e=float(np.max(abs(np.asarray(a,ld)-np.asarray(b,ld))/np.maximum(np.asarray(denom,ld),1e-300)))
 worst[key]=max(worst.get(key,0.),e);check(e<tol)
for k,h in J['inputs'].items():check(sha(D/k)==h)
check(sha(P/'model.py')==J['modelSha'])
geom=np.load(D/'Q-103/geometry.npz');A=geom['area'].astype(ld);xyz=geom['xyz'].astype(ld)
g=ld('3.71');cp=ld(735);omega=ld('7.088e-5');radius=ld('3396190');Cs=ld(40000);Cd=ld(200000)
# Ensure independently specified finite capacity constants correspond exactly to actual Q95.
check(model.CS==Cs and model.CD==Cd)
nodecases=[];nodewant=[];casefields={}
for c in J['cases']:
 ar=c['archive'];p=P/ar['name'];check(p.stat().st_size==ar['bytes']<800000);check(sha(p)==ar['sha256'])
 F=np.load(p,allow_pickle=False);R=ld(str(c['R']));xc=ld(str(c['xc']));mm=ld(str(c['mm']))
 s,T,u,z,Ts,Td=(F[k].astype(ld) for k in ('s','T','u','z','Ts','Td'))
 s0,T0,u0,Ts0,Td0=(F[k].astype(ld) for k in ('s0','T0','u0','Ts0','Td0'))
 def hydro(s,T,u):
  pb=g*s.sum(axis=1);pi=g*s[:,1];h=R*T[:,0]/g*np.log(pb/pi)
  E=cp*s*T+g*z[:,None]*s+.5*s*np.sum(u*u,axis=2)+np.column_stack((-pi*h,pi*h))
  Jabs=omega*radius**2*(1-xyz[:,2,None]**2)*s+radius*s*(xyz[:,0,None]*u[:,:,1]-xyz[:,1,None]*u[:,:,0])
  return pb,pi,h,E,Jabs
 pb0,pi0,h0,E0,J0=hydro(s0,T0,u0);pb,pi,h,E,J1=hydro(s,T,u)
 for k,v in [('Pb0',pb0),('Pi0',pi0),('Pb',pb),('Pi',pi),('h0',h0),('h',h)]:err('commonHydro',F[k],v,1e-10)
 err('fixedInterface',z+h0,c['ziM'],1e-9)
 check(np.min(s)>0 and np.all(T>=155) and np.all(T<=310))
 X=np.load(D/'Q-103'/prev['inputs'][c['index']]['archive']['name'],allow_pickle=False)
 err('canonicalPb',pb0,X['pressurePa'],1e-10)
 err('canonicalLocalStock',s0.sum(axis=1),X['sigma'],1e-13,X['sigma'])
 err('globalLocalSpeciesStock',A@F['spec0'].sum(axis=1).astype(ld),A@X['speciesKgM2'].astype(ld),1e-13,np.maximum(1,A@X['speciesKgM2'].astype(ld)))
 err('globalSpeciesClosed',A@F['spec'].sum(axis=1).astype(ld),A@F['spec0'].sum(axis=1).astype(ld),1e-13,np.maximum(1,A@F['spec0'].sum(axis=1).astype(ld)))
 err('layerMass',A@s,A@s0,1e-13,A@s0)
 dE=A@(E-E0);W=A@(F['sourceWork'].astype(ld)+F['dynamicWork'].astype(ld));hSrc=A@F['layerHeat'].astype(ld);groundDelta=A@(Cs*(Ts-Ts0)+Cd*(Td-Td0));gSrc=A@(F['surfaceHeat'].astype(ld)+F['deepHeat'].astype(ld));net=A@(F['ASR'].astype(ld)-F['OLR'].astype(ld));escale=A@np.sum(abs(E0),axis=1)+A@(Cs*Ts0+Cd*Td0)
 err('layerEnergy',dE,hSrc+np.array([-W,W]),1e-13,escale)
 err('groundEnergy',groundDelta,gSrc,1e-13,escale)
 err('energyTOA',dE.sum()+groundDelta,net,1e-13,escale)
 torque=np.array(c['torque'],dtype=ld);dJ=A@(J1-J0);Jscale=np.max(abs(A@J0))
 err('layerAbsoluteJ',dJ,torque.sum(axis=0),1e-13,Jscale)
 err('inertial',dE.sum()+groundDelta+omega*dJ.sum(),net+omega*torque[0].sum(),1e-13,escale+abs(omega*(A@J0).sum()))
 err('interfaceTorquePair',torque[1].sum(),0,1e-14,max(1,abs(torque[1,0])))
 pr=np.column_stack(((pb0+pi0)/2,pi0/2))/100*(xc+(1-xc)*ld('.75'))/ld('.9875')
 err('openingOpticalPressure',F['pr0'],pr,1e-11)
 check(c['allStageMidpressureRangeMbar'][0]>=.2 and c['allStageMidpressureRangeMbar'][1]<=200)
 rms=np.sqrt(A@np.sum(u*u,axis=2)/A.sum());err('windRMS',rms,c['finalWindRMS'],1e-13)
 if c['mode']=='off':check(c['sourceOffParity']<1e-12 and max(c['finalWindRMS'])<1e-9)
 elif c['mode']=='heat-only':check(np.array_equal(s,s0) and np.array_equal(u,u0))
 else:check(max(c['finalWindRMS'])>1e-6 and np.max(abs(F['ASR']))>0)
 for idx in [int(np.argmin(pb0)),int(np.argmax(pb0)),137]:
  sN=np.asarray(s0[idx],float);tN=np.asarray(T0[idx],float);pN=float(pb0[idx]);tSN=float(Ts0[idx])
  nodecases.append(dict(Ts=tSN,Ta=tN.tolist(),p=pN,pc=pN*float(xc),mm=float(mm),w=(sN/sN.sum()).tolist()))
  f=model.orig([tSN],[tN],[sN],xc=float(xc),mm=float(mm));nodewant.append([float(f[0][0]),*f[1][0].tolist(),float(f[2][0]),float(f[3][0]),float(f[4][0])])
 casefields[(c['index'],c['extraHeightM'],c['mode'],c['dt'])]=c
# Original independent JS implementation: actual per-cell mass weights and evolving
# mixture; no table clamp accepted.
js="import {spectralLW} from "+json.dumps((D/'Q-13/energy/non-gray.mjs').resolve().as_uri())+";const a=JSON.parse(process.argv[1]);console.log(JSON.stringify(a.map(d=>{let r=spectralLW(d.Ts,d.Ta,d.pc/100,{pressureMbar:d.p/100,weights:d.w,meanMolarMass:d.mm,epsSurface:.96});return {v:[r.netLWsurface,...r.netLWlayers,r.olr,r.downLW[0],r.upLW[0]],d:r.domain}})));"
jj=json.loads(subprocess.check_output(['node','--input-type=module','-e',js,json.dumps(nodecases)]))
check(all(not a['d']['pClamped'] and not a['d']['temperatureClamped'] for a in jj));err('Q13NodeLW',np.array([a['v'] for a in jj]),np.array(nodewant),1e-8)
# Independent discriminating control: a constant local pressure ratio retains
# global layer masses but yields sloping interface and variable Pi. For equal
# isothermal T, pressure changes and interface slope can cancel exactly; test
# actual Q84 instead of assuming this initialisation causes false wind.
r,X,z,s,T,u,Ts,Td,zi=model.setup(8,5000.)
frac=float(model.a@s[:,1]/(model.a@s.sum(axis=1)));sigma=X['sigma'];alt=np.column_stack(((1-frac)*sigma,frac*sigma))
err('wrongSplitMass',model.a@alt,model.a@s,1e-13,model.a@s)
rr,initial,final=model.q84.run(model.m,z,alt,T,u,600.,100.)
check(max(rr['finalWindRms'])<1e-8)
guard=False
try:model.run(0,60000.,100.,100.,'coupled')
except ValueError as e:guard='pressure' in str(e)
check(guard)
out=dict(checks=count,maxResiduals=worst,Q13NodeCases=len(jj),alternativeLocalPressureRatio=dict(globalUpperFraction=frac,windRMS=rr['finalWindRms'],initialInterfaceRange=rr['initialInterfaceRange'],initialPressureRange=rr['initialPressureRange']),strictRejected=guard)
(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
