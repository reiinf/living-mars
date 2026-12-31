"""Freeze actual optical inputs and native archived outputs; not simulated state."""
from pathlib import Path
import sys,json,hashlib,time,statistics,numpy as np
P=Path(__file__).resolve().parent;D=P.parent;sys.path.insert(0,str(D/'Q-136'))
import accelerated as a
m=a.q130;c=a.coupled;q89=m.q89
sha=lambda x:hashlib.sha256(x).hexdigest()
M=dict(sources={},cases=[],table={},constants=dict(g=m.g,XC=m.Q.XC,MM=m.Q.MM,R=m.P0.R,Rv=m.P0.Rv,NA=q89.NA,SIG=q89.SIG,K0=m.K0,SENS=c.q95.SENS,COND=c.q95.COND,XC_dry=c.q95.q83.XCO2,MM_dry=c.q95.q89.MM))
def source(p):
 p=D/p;M['sources'][str(p.relative_to(D))]=sha(p.read_bytes());return p
for f in ('Q-130/model.py','Q-136/accelerated.py','Q-125/model.py','Q-119/model.py','Q-95/model.py','Q-89/model.py','Q-101/model.py','Q-126/optics.py','Q-114/model.py','Q-13/energy/opacity.json'):source(f)
def save(name,v):
 b=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(b));p=P/name;p.write_bytes(b.tobytes());assert p.stat().st_size<800000;return dict(file=name,bytes=p.stat().st_size,shape=list(b.shape),sha256=sha(p.read_bytes()))
for k,v in dict(K=q89.K,FT=q89.FT,TT=q89.TT,PP=q89.PP,idx=q89.idx,weight=q89.weight,OUT=m.base.q119.OUT,OP=m.OP).items():M['table'][k]=save('table-'+k+'.bin',v)
def pack(q,T,Ts,Td,S,mu,alb,dt):
 return np.column_stack((q[:,:,[0,5,6,7]].reshape(len(q),8),T,Ts,Td,S,mu,alb,np.full(len(q),dt)))
# q130 output: [ASR, OLR, surface, low, up, deep, reflection, cloudSW0,1, groundLW, airLW0,1, groundSW, airSW0,1, tau0,1, pr0,1] in W except tau/pr
def ref130(f,pr):
 return np.column_stack((f['ASR'],f['OLR'],f['surfaceHeat'],f['layerHeat'],f['deepHeat'],f['reflection'],f['cloudSW'],f['groundLW'],f['airLW'],f['groundSW'],f['airSW'],f['tau'],pr))
def ref136(f,tau):
 n=len(tau);get=lambda k,shape:f[k] if k in f else np.zeros(shape);return np.column_stack((f['ASR'],f['OLR'],f['surfaceHeat'],f['layerHeat'],f['deepHeat'],get('cloudReflection',n),get('cloudSW',(n,2)),get('cloudLWDelta',(n,3)),get('cloudSWDelta',(n,3)),tau,f['spectralPressure']))
def timing(fn):
 fn();times=[]
 for j in range(3):
  t=time.process_time();w=time.perf_counter();fn();times.append(dict(cpu=time.process_time()-t,wall=time.perf_counter()-w))
 return dict(repeats=times,medianCPU=statistics.median(v['cpu']for v in times))
def q130_flux(Ts,T,q,S,mu,alb,tau,flags):
 return m.lw(Ts,T,q,flags[1],flags[2]),m.sw(S,mu,alb,tau,flags[0])
for fam in ('archive22','sphere_cold_seed','sphere_cold_surface','sphere_dry'):
 for mode,flags in (('both',(True,True,True)),('clear',(False,False,True)),('sw_only',(True,False,True)),('lw_abs',(False,True,False))):
  name=fam+'-'+mode;path=D/'Q-130'/(name+'.npz')
  if not path.exists():continue
  source(str(path.relative_to(D)))
  with np.load(path) as f:
   q,geo=m.base.q114.q108.geometry(f['q0'],f['z']);T=geo['T'];Ts,Td,_=m.Q.col.ground.surface_decode(f['s0'],m.P0,m.Q.CS,m.Q.CD);inp=pack(q,T,Ts,Td,f['S'],f['mu'],f['alb'],30.)
   args=(Ts,T,q,f['S'],f['mu'],f['alb'],f['tau'],flags);lw,sw=q130_flux(*args);ref=ref130(f,lw[3]['pr']);assert np.array_equal(T,f['T'])
   # archived group diagnostics preserved, reference from the immutable archive itself
   ids=f['sample'].astype(int);diag=np.column_stack([ids,*[f['lw'+k].reshape(len(ids),-1)for k in ('gt','ce','cs','R','Tr','Em','U','D','B')],*[f['sw'+k].reshape(len(ids),-1)for k in ('direct','U','D','coeff')]])
   row=dict(name=name,kind='q130',flags=list(flags),n=len(q),input=save(name+'-in.bin',inp),output=save(name+'-out.bin',ref),diagnostic=save(name+'-diag.bin',diag),sample=ids.tolist(),clouds=int(np.count_nonzero(f['ice'].sum(1)>0)),maxTau=float(f['tau'].max()),timing=timing(lambda:q130_flux(*args)))
   M['cases'].append(row);print(name,len(q),row['timing']['medianCPU'],flush=True)
# Q136 reconstruct exact heat input using actual Q114 book/mix/fall under Q124.
for case in ('seeded_cloud10800','seeded_clear10800','seeded_cloud_sol'):
 for path in sorted((D/'Q-136').glob(case+'-stage*.npz')):
  name=path.stem;source(str(path.relative_to(D)));clouds='clear' not in case
  with np.load(path)as f:
   _,_,z,mesh,p0,*_=a.x.init('cold_seed');rec=f['record'];dt=float(rec[0]);omega=c.OMEGA
   with a.scoped(p0,clouds=clouds,candidate=True,cache=False):
    q,geo,*_=c.book(f['pre_q'],f['pre_s'],z,mesh,omega,p0)
    q,_,_=c.vertical_mix(q,z,mesh,dt,1000.,omega,p0);q,_,_=c.vertical_fall(q,z,mesh,dt,3e-6,omega,True,p0)
    qraw=q;q,geo=c.q108.geometry(q,z,p0);Ts,Td,_=c.ground.surface_decode(f['pre_s'],p0,c.CS,c.CD);S=c.q101.q83.sun(mesh,rec);lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
    # Native frozen source ledger directly checked before exporting.
    _,_,_,fr=c.heat(qraw,f['pre_s'],z,mesh,rec,omega,True,p0)
    replayResidual={k:float(np.max(abs(fr[k]-f[k]))) for k in ('ASR','OLR','surfaceHeat','layerHeat','deepHeat','spectralPressure')};assert max(replayResidual.values())<1e-8,(name,replayResidual)
    def opt_path():
     clear=a.spectral(q,geo,Ts,p0,wet_chunk=64);ix=np.flatnonzero(c.q108.constituent(q)[:,:,2].sum(1)>0)
     if clouds and len(ix):lw=m.lw(Ts[ix],geo['T'][ix],q[ix],True);sw=m.sw(S[ix],S[ix]/rec[3],alb[ix],f['cloudTau'][ix],True)
    tau=m.K0*2.5*m.ice(q);row=dict(name=name,kind='q136',flags=[clouds,clouds,True],n=len(q),input=save(name+'-in.bin',pack(q,geo['T'],Ts,Td,S,S/rec[3],alb,dt)),output=save(name+'-out.bin',ref136(f,tau)),clouds=int(np.count_nonzero(tau.sum(1)>0)),maxTau=float(tau.max()),replayResidual=replayResidual,timing=timing(opt_path))
    M['cases'].append(row);print(name,row['timing']['medianCPU'],flush=True)
(P/'manifest.json').write_text(json.dumps(M,indent=2,allow_nan=False)+'\n')
