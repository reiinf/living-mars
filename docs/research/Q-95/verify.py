import model as m,numpy as np,json,hashlib,math
from pathlib import Path
P=m.P;R=json.loads((P/'results.json').read_text());ld=np.longdouble;sha=lambda b:hashlib.sha256(b).hexdigest();assert sha((P/'model.py').read_bytes())==R['modelSha']
for k,v in R['sourceSha'].items():assert sha((m.D/k).read_bytes())==v
rows=[];states=[];na=0
for c in R['cases']:
 cfg=c['config'];mesh,z,si,Ti,ui=m.q84.setup(cfg['level'],cfg['terrain'],omega=cfg['omega']);a=mesh.area.astype(ld);X=mesh.xyz.astype(ld);rr=ld(mesh.radius);omega=ld(cfg['omega']);g=ld(m.G);cp=ld(m.CP);rd=ld(m.R);f=P/c['archive']['name'];assert f.stat().st_size==c['archive']['size'] and f.stat().st_size<=800000 and sha(f.read_bytes())==c['archive']['sha256']
 with np.load(f,allow_pickle=False) as ff:assert set(ff.files)==set(c['spatial']);v={k:ff[k] for k in ff.files}
 for k,x in v.items():assert x.dtype.str=='<f8' and list(x.shape)==c['spatial'][k]['shape'] and sha(x.tobytes())==c['spatial'][k]['sha256']
 assert np.array_equal(v['s0'],si) and np.array_equal(v['T0'],Ti) and np.array_equal(v['u0'],ui) and np.array_equal(v['z'],z)
 na+=len(v);states.append(v);x={k:q.astype(ld) for k,q in v.items()};Z=x['z']
 # Independent hydrostatic integral: ∫P dz=RσT; lower G=RσTl−Pi h, upper G=RσTu+Pi h, add terrain and KE.
 def book(s,T,u,Ts,Td):
  Pi=g*s[:,1];Pb=g*s.sum(axis=1);h=rd/g*T[:,0]*np.log(Pb/Pi);H=cp*s*T;PV=rd*s*T;U=H-PV;Gpot=PV+np.column_stack((-Pi*h,Pi*h))+g*Z[:,None]*s;KE=.5*s*np.sum(u*u,axis=2);E=U+Gpot+KE;J=rr*s*(X[:,0,None]*u[:,:,1]-X[:,1,None]*u[:,:,0])+omega*rr**2*(1-X[:,2,None]**2)*s
  return a@s,a@E,a@J,a@(m.CS*Ts+m.CD*Td),h
 M0,E0,J0,Eg0,h0=book(x['s0'],x['T0'],x['u0'],x['Ts0'],x['Td0']);M,E,J,Eg,h=book(x['s'],x['T'],x['u'],x['Ts'],x['Td']);net=a@(x['ASR']-x['OLR']);W=a@(x['sourceWork']+x['dynamicWork']);heat=a@x['layerHeat'];torque=np.asarray(c['torque'],dtype=ld);scale=max(1.,abs(E0.sum()+Eg0));Jscale=max(1.,abs(J0).sum());inertialScale=max(1.,abs(E0.sum()+Eg0+omega*J0.sum()));dr=E.sum()-E0.sum()+Eg-Eg0
 err=dict(mass=float(np.max(abs(M-M0)/M0)),totalEnergy=float(abs(dr-net)/scale),layerEnergy=float(np.max(abs(E-E0-heat-np.array([-W,W])))/scale),groundEnergy=float(abs(Eg-Eg0-a@(x['surfaceHeat']+x['deepHeat']))/scale),absoluteJ=float(np.max(abs(J-J0-torque.sum(axis=0)))/Jscale),inertialEnergy=float(abs(dr-net+omega*((J-J0).sum()-torque[0].sum()))/inertialScale),partitionJm2=float(np.max(abs(x['layerHeat'].sum(axis=1)+x['surfaceHeat']+x['deepHeat']-x['ASR']+x['OLR']))))
 assert max(err[k] for k in err if k!='partitionJm2')<1e-10 and err['partitionJm2']<1e-5
 assert np.min(x['s'])>0 and np.min(x['ASR'])>=0 and np.min(x['OLR'])>=0
 if not cfg['enabled']:assert all(np.count_nonzero(x[k])==0 for k in ('ASR','OLR','layerHeat','surfaceHeat','deepHeat','sourceWork','sensible','conductive')) and np.array_equal(v['Ts'],v['Ts0']) and np.array_equal(v['Td'],v['Td0'])
 lat=np.arcsin(X[:,2]);lon=np.arctan2(X[:,1],X[:,0]);I=np.zeros(mesh.n,dtype=ld);day=m.q83.forcing(cfg['seconds'],cfg['dt']);last=0.
 for dt,t,Ls,S,OB in day:
  assert abs(t-last-dt/2)<1e-9;last+=dt;de=np.arcsin(np.sin(np.deg2rad(OB))*np.sin(np.deg2rad(Ls)));I+=dt*S*np.maximum(0,np.sin(lat)*np.sin(de)+np.cos(lat)*np.cos(de)*np.cos(lon+2*np.pi*t/m.q83.SOL))
 alb=np.where(abs(np.rad2deg(np.asarray(lat,float)))>=50,np.where(lat>0,.20,.30),.23);solerr=float(np.max(abs(I-x['incident'])));asrerr=float(np.max(abs(((1-alb)*I if cfg['enabled'] else 0)-x['ASR'])));assert max(solerr,asrerr)<1e-5;light=I>0;dark=~light
 rows.append(dict(config=cfg,residuals=err,solarJm2=solerr,ASRJm2=asrerr,netTOAJ=float(net),sourceWorkJ=float(a@x['sourceWork']),dynamicWorkJ=float(a@x['dynamicWork']),dayGroundK=float(a[light]@x['Ts'][light]/sum(a[light])),nightGroundK=float(a[dark]@x['Ts'][dark]/sum(a[dark])),windRms=[float(np.sqrt(a@np.sum(x['u'][:,j]**2,axis=1)/sum(a))) for j in range(2)]))
for v in states[1:]:assert all(np.array_equal(v[k],states[0][k]) for k in ('s0','T0','u0','Ts0','Td0','z'))
print(json.dumps(dict(arrays=na,sourceHashes=len(R['sourceSha']),cases=rows,matchedInitialExact=True),indent=2,allow_nan=False))
