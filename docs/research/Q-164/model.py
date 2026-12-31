"""Finite fine-column atmosphere + layered soil response with actual Q126 optics.
Only a disjoint area share of archived Q149/Q152 parent atmosphere; no global H.
Preserve existing surface/deep capacities; TES I controls conditional conductivity.
"""
from pathlib import Path
from types import SimpleNamespace
import sys,importlib.util,math,json,subprocess,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q149=load('q164_q149','Q-149/model.py');q122=q149.q122;q116=q149.q116
_saved={k:sys.modules.pop(k,None)for k in ('model','experiment')};_path=sys.path.copy()
try:batch=load('q164_batch','Q-132/batch.py')
finally:
 sys.path[:]=_path
 for k,v in _saved.items():
  sys.modules.pop(k,None)
  if v is not None:sys.modules[k]=v
coupled=batch.coupled;atm=coupled.q108;p=coupled.p;G,CS,CD,OMEGA=coupled.G,coupled.CS,coupled.CD,coupled.OMEGA;ground=coupled.ground
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()

def forcing(seconds,dt,day,tstart):
 js="import {orbit,OB,DAY} from "+json.dumps((D/'Q-11/energy/thermal.mjs').as_uri())+";const [sec,dt,d,t0]=process.argv.slice(1).map(Number);let r=[];for(let t=0;t<sec;){let h=Math.min(dt,sec-t),tm=t0+t+h/2,o=orbit(d+tm/DAY);r.push([h,tm,o.ls,o.swNormal,OB]);t+=h;}console.log(JSON.stringify(r));"
 return json.loads(subprocess.check_output(['node','--input-type=module','-e',js,str(seconds),str(dt),str(day),str(tstart)]))
def rotate(v,a,b):
 # Minimal proper rotation from original parent radial normal to fine normal,
 # exact speed to roundoff, preserving tangent momentum and KE.
 ax=np.cross(a,b);c=float(np.dot(a,b));return v+np.cross(ax,v)+np.cross(ax,np.cross(ax,v))/(1+c)

def opening(source='warm_mobile',mode='legacy',cv=1.008e6,nDeep=5):
 if source=='fast_retained':
  file=D/'Q-152/fast-step5.npz';old=np.load(file,allow_pickle=False);orig=q149.opening('held','hellas',True,True)
  qG,sG,T,I,L=[old[k]for k in('globalQ1','globalS1','route_T1','route_I1','route_L1')];extra=old['extra'];book=old['book'].astype(np.longdouble);inactive=float(old['pore_poreAfter'].sum());deepT=orig['openingDeepTAfter'];case='held';site='hellas';tstart=88775.+360.
 else:
  file=D/'Q-149'/(source+'-opening.npz');old=np.load(file,allow_pickle=False);rows=json.load(open(D/'Q-149/results.json'))['cases'];r=next(x for x in rows if x['label']==source);case=r['case'];site=r['site'];deepT=r['openingDeepTAfter'];qG,sG,T,I,L=[old[k]for k in ('q0','s0','T0','I0','L0')];book=old['openingQ132Book'].astype(np.longdouble);inactive=r['inactiveKg'];extra=old['openingExtra'];tstart=88775.
  orig=q149.opening(case,site,r['config']['active'],r['config']['warm'])
 # Actual Q149 source bank, outside holds existing sealed/frozen stock and
 # rest of the planet. No duplicate activated Q116 water or extra pore bank.
 fp=orig['fp'];j=fp['parent'];A=fp['A'].ravel();z=fp['z'].ravel();m0=fp['m'];xyz=q122.fineXYZ(fp).reshape(-1,3)
 m=SimpleNamespace(n=len(A),area=A,xyz=xyz,radius=m0.radius)
 q=np.repeat(qG[j:j+1],m.n,axis=0)
 for k in range(m.n):
  for l in range(2):q[k,l,1:4]=rotate(q[k,l,1:4],m0.xyz[j],xyz[k])
 q,aa=atm.geometry(q,z,p)
 # Exact original T/phase and capacity; independent Q45 absolute energy gauge,
 # no hidden extra heat; fixed outside offset includes the gauge and original
 # geographic orbital-datum remap (not usable heat).
 Ts=T.ravel();W=(I+L).ravel()/A;Lf=L.ravel()/A;s=np.zeros((m.n,4))
 for i in range(m.n):
  frac=Lf[i]/W[i] if W[i]>0 else (1. if Ts[i]>ground.Tm else 0.)
  s[i]=ground.surface_state(np.array([W[i]]),np.array([Ts[i]]),np.array([deepT]),SimpleNamespace(n=1),p,CS,CD,liquid_fraction=frac)[0]
 if mode=='legacy':nDeep=1
 if type(nDeep)is not int or nDeep<1 or cv<=0:raise ValueError('finite thermal layers')
 Cdeep=np.full(nDeep,CD/nDeep);td=np.full((m.n,nDeep),deepT)
 # TES strictly masked day/night. Day and night are separate alternatives,
 # not one fitted value and not manufactured time-varying interpolation.
 if mode=='legacy':
  inertia=np.zeros(m.n);lam=np.zeros(m.n);dz=np.array([CS,CD])/cv;K=np.full((m.n,1),coupled.q95.COND);mask=np.ones(m.n)
 else:
  if mode not in ('day','night'):raise ValueError('TES mode')
  obs=next(r for r in json.load(open(D/'Q-158/observations.json'))['footprints']if r['region']==site);mask=np.array(obs[mode+'_validAreaFractionByCell']).ravel()
  if np.any(mask<1-1e-12):raise ValueError('TES incomplete measured mask in fine crop; no spatial fill')
  inertia=np.array(obs[mode+'_conditionalMeanByCell'],float).ravel();lam=inertia**2/cv
  dz=np.r_[CS,Cdeep]/cv;K=lam[:,None]/(.5*(dz[:-1]+dz[1:]))[None,:]
 B=book_local(q,s,z,m);outside=book-B
 if outside[1]<0:raise ArithmeticError('negative outside stock')
 whole=orig['bank'].astype(np.longdouble).sum()+book[1];original=orig['bank0'].astype(np.longdouble).sum()
 if abs(whole-original)>.3:raise ArithmeticError(('one lineage',float(whole-original)))
 return dict(source=source,sourceSHA=sha(file),q=q,s=s,td=td,Cdeep=Cdeep,K=K,Cv=cv,lam=lam,inertia=inertia,mask=mask,dz=dz,m=m,z=z,fp=fp,parent=j,mode=mode,case=case,site=site,day=171.745 if case=='held'else 0.,tstart=tstart,local0=B,outside=outside,whole0=book,bank=orig['bank'],bank0=orig['bank0'],inactive=inactive,openingFineI=I,openingFineL=L,openingDeepT=deepT,openingTs=Ts,origParentQ=qG[j],origParentZ=orig['z'][j],origParentXYZ=m0.xyz[j],openingRemapGroundE=float(np.sum(A*s[:,1],dtype=np.longdouble)-np.sum(q122.solidH(T,I,L,orig['C'],fp['A']),dtype=np.longdouble)),openingLocalAtmosphereMass=float(np.sum(q[:,:,0]*A[:,None],dtype=np.longdouble)),openingLocalAtmosphereWater=float(np.sum(q[:,:,5]*A[:,None],dtype=np.longdouble)))

def book_local(q,s,z,m):
 _,_,b,_,_=coupled.book(q,s,z,m,OMEGA,p);return np.sum(m.area[:,None].astype(np.longdouble)*b.astype(np.longdouble),axis=0,dtype=np.longdouble)

def diffuse(H,W,td,C,K,dt):
 """Backward Euler conservative coupled enthalpy/linear interior, insulated
 bottom. Solve interior affine response to surface T, then actual Q45 phase
 enthalpy monotone root including triple-point latent plateau."""
 nd=len(C);M=np.diag(C/dt)
 for j in range(nd):
  M[j,j]+=K[j]
  if j>0:M[j,j-1]-=K[j]
  if j<nd-1:M[j,j]+=K[j+1];M[j,j+1]-=K[j+1]
 rhs=C*td/dt;v=np.zeros(nd);v[0]=K[0]
 a=np.linalg.solve(M,rhs);b=np.linalg.solve(M,v)
 def f(t,kind):return CS*t+W*ground.hs(t,kind,p)+dt*K[0]*((1-b[0])*t-a[0])
 hmi=f(ground.Tm,'ice');hml=f(ground.Tm,'liquid')
 if H<hmi:
  if H<f(ground.Tlo,'ice'):raise ValueError('TES surface below Q45 phase domain')
  t=brentq(lambda T:f(T,'ice')-H,ground.Tlo,ground.Tm,xtol=1e-10)
 elif H>hml:
  if H>f(ground.Thi,'liquid'):raise ValueError('TES surface above Q45 phase domain')
  t=brentq(lambda T:f(T,'liquid')-H,ground.Tm,ground.Thi,xtol=1e-10)
 else:t=ground.Tm
 tdn=a+b*t
 flux=dt*K*(np.r_[t,tdn[:-1]]-tdn);Hn=H-flux[0];res=(Hn-H)+np.dot(C,tdn-td)
 if abs(res)>2e-5 or np.any((tdn<ground.Tlo)|(tdn>ground.Thi)):raise ArithmeticError(('thermal finite layer book',res))
 return Hn,tdn,flux,t,res

def step(q,s,td,x,record,radiation=True):
 dt=record[0];m=x['m'];z=x['z'];K=x['K'];C=x['Cdeep'];q0=q.copy();s0=s.copy();td0=td.copy();before=book_local(q0,s0,z,m)
 # Actual Q114 local sequence: mix/fall, Q126 actual spectral/cloud source,
 # then either original Q45 thermal capacity or new conservative conduction,
 # then actual Q45 lower settling and vapor exchange. Horizontal closed.
 qm,lm,fm=coupled.vertical_mix(q,z,m,dt,1000.,OMEGA,p);qf,lf,ff=coupled.vertical_fall(qm,z,m,dt,3e-6,OMEGA,True,p)
 # Actual Q132 exact batched cloud heat, no extrapolated forcing. The old
 # internal conduction is removed exactly once if using multilayer.
 qr,sr,led,fr=batch.BATCH(qf,s,z,m,record,OMEGA,radiation,p)
 ext=fr['surfaceHeat']+fr['conductive'];surface0=s[:,1].copy();deep0=td.copy()
 if x['mode']=='legacy':
  sn=sr.copy();tdn=sn[:,2:3]/CD;flux=fr['conductive'][:,None];res=np.zeros(m.n)
 else:
  sn=s.copy();tdn=td.copy();flux=np.zeros((m.n,len(C)));res=np.zeros(m.n)
  for i in range(m.n):
   sn[i,1],tdn[i],flux[i],_,res[i]=diffuse(float(s[i,1]+ext[i]),float(s[i,0]),td[i],C,K[i],dt)
  sn[:,2]=tdn@C
 # actual pressure/moist ground exchange; surface check and vapor rate unchanged
 qn,sg,lg,fg=coupled.ground_exchange(qr,sn,z,m,dt,3e-7,3e-6,True,OMEGA,p)
 if not np.array_equal(sg[:,2],sn[:,2]):raise ArithmeticError('ground exchange double deep debit')
 TS,TD,L=ground.surface_decode(sg,p,CS,CD);after=book_local(qn,sg,z,m)
 toa=np.sum(m.area.astype(np.longdouble)*(fr['ASR']-fr['OLR']).astype(np.longdouble),dtype=np.longdouble)
 diff=after-before;diff[2]-=toa
 rel=np.asarray(abs(diff)/np.maximum(1.,abs(before)),float)
 if max(rel)>3e-11:raise ArithmeticError(('local whole pressure/water energy/J',rel))
 ar=dict(q0=q0,s0=s0,td0=td0,q_mix=qm,q_fall=qf,q_rad=qr,s_rad=sr,s_pre_ground=sn,td1=tdn,q1=qn,s1=sg,T1=TS,L1=L,ext=ext,flux=flux,rad_layer=fr['layerHeat'],rad_surface=fr['surfaceHeat'],rad_old_conductive=fr['conductive'],rad_ASR=fr['ASR'],rad_OLR=fr['OLR'],rad_incident=fr['incident'],rad_sensible=fr['sensible'],thermal_res=res,ground_ice=fg['ice_settled'],ground_evap=fg['evaporated'],ground_dep=fg['deposited'],ground_vapour_energy=fg['vapour_energy'],ground_condensate_energy=fg['condensate_energy'],ground_angular=fg['groundAngular'],book0=np.asarray(before,float),book1=np.asarray(after,float),record=np.array(record))
 return qn,sg,tdn,dict(toa=float(toa),localResidual=np.asarray(diff,float).tolist(),localRelative=rel.tolist(),surfaceT=TS,liquid=L,ice=sg[:,0]-L,airV=qn[:,:,6].sum(axis=1),airIce=atm.constituent(qn)[:,:,2].sum(axis=1),settled=fg['ice_settled'],evap=fg['evaporated'],dep=fg['deposited'],flux=flux,maxCellThermalResidual=float(abs(res).max())),ar
