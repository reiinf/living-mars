"""Conservative passive dry constituents on *actual* Q37 and Q84 common face flux.
No chemistry, variable-mixture EOS feedback, diffusion, source, IX change.
"""
from pathlib import Path
import sys,importlib.util,math,json,hashlib,io,zipfile
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q103=load('q113_q103',D/'Q-103/model.py');q37=q103.q37;q84=load('q113_q84',D/'Q-84/experiment.py');species=q103.keys;M=q103.masses;g=q103.g;Rg=q103.MOLAR
assert species==['co2','n2','ar','o2','co','other']
# No live import or recalculation of world history necessary: archived Q103 exact IX samples.
q103results=json.loads((D/'Q-103/results.json').read_text());snap=q103.snap['snapshots']
def source(i):
 r=q103results['inputs'][i];s=snap[i];path=D/'Q-103'/r['archive']['name'];assert hashlib.sha256(path.read_bytes()).hexdigest()==r['archive']['sha256']
 with np.load(path,allow_pickle=False) as f:X={k:f[k].copy() for k in f.files}
 m=q37.Mesh(2,q103.R)
 with np.load(D/'Q-103/geometry.npz',allow_pickle=False) as f:assert np.array_equal(f['xyz'],m.xyz) and np.array_equal(f['area'],m.area)
 kg=np.array([s['drySpecies'][k]['kgM2'] for k in species]);C=X['speciesKgM2'];assert np.max(abs(m.area@C-kg*m.area.sum())/np.maximum(1,kg*m.area.sum()))<1e-12
 return m,r,X,kg

def area_expand(a,ndim):return np.asarray(a).reshape((len(a),)+(1,)*(ndim-1))
def stock(C,m):return np.sum(area_expand(m.area,C.ndim)*np.asarray(C,dtype=np.longdouble),axis=0,dtype=np.longdouble)
def split_once(C,s,F,dt,m,target):
 """Signed shared F kg/s, shape edges[,layers]. Conservative; no post normalization.
 Use long-double species ledger, per-stage common donor bound; mass flux read-only.
 """
 C=np.asarray(C,dtype=np.longdouble);s=np.asarray(s,dtype=np.longdouble);F=np.asarray(F,dtype=np.longdouble);target=np.asarray(target,dtype=np.longdouble)
 if C.shape!=s.shape+(len(species),) or s.shape[0]!=m.n or F.shape!=(len(m.l),)+s.shape[1:] or target.shape!=s.shape or not math.isfinite(dt) or dt<0:raise ValueError('geometry and dt')
 if not all(np.all(np.isfinite(v)) for v in (C,s,F,target)) or np.min(C)<0 or min(s.min(),target.min())<=0:raise ValueError('finite positive mixture and nonnegative species')
 closure=float(np.max(abs(C.sum(axis=-1)-s)/s));
 if closure>5e-12:raise ValueError('initial species closure')
 A=area_expand(m.area,s.ndim);gross=np.zeros_like(s);np.add.at(gross,m.l,np.maximum(F,0));np.add.at(gross,m.r,np.maximum(-F,0));donor=float(np.max(dt*gross/(A*s)))
 if donor>1+1e-15:raise ValueError('aggregate donor mass exceeds stock; reduce dt in parent mover')
 # Fractions normalized by constituent total (computed once). This only constructs flux, not a local mass correction.
 frac=C/C.sum(axis=-1)[...,None];don=F>=0;face=np.where(don[...,None],frac[m.l],frac[m.r]);Q=F[...,None]*face;div=np.zeros_like(C);np.add.at(div,m.l,-Q);np.add.at(div,m.r,Q);out=C+dt*div/A[...,None]
 if np.min(out)<0:raise ValueError('negative species even at aggregate bounded flux')
 sg=np.zeros_like(s);np.add.at(sg,m.l,-F);np.add.at(sg,m.r,F);expected=s+dt*sg/A;massErr=float(np.max(abs(expected-target)/np.maximum(s,target)));closureOut=float(np.max(abs(out.sum(-1)-target)/target));faceErr=float(np.max(abs(Q.sum(-1)-F)/np.maximum(1,abs(F))))
 if max(closureOut,massErr,faceErr)>5e-12:raise ValueError('incompatible actual common mass ledger')
 return out,Q,dict(donor=donor,closure=closureOut,massErr=massErr,faceErr=faceErr)
def ssp(C,s,F1,F2,dt,m,s1,sn):
 first,Q1,a=split_once(C,s,F1,dt,m,s1);# stage2 Euler endpoint = 2*sn - s (SSP convex average)
 s2=2*np.asarray(sn,dtype=np.longdouble)-s;second,Q2,b=split_once(first,s1,F2,dt,m,s2);out=.5*(C+second)
 assert np.max(abs(out.sum(-1)-sn)/sn)<5e-12
 return out,Q1,Q2,{k:max(a[k],b[k]) for k in a}
def perturb(C,m):
 """Finite indigenous gas redistribution. Exchange equal CO2 mass between cells.
 Mode construction uses exact area-weighted mean at initialization, never during transport.
 """
 C=np.array(C,dtype=np.longdouble,copy=True);S=C.sum(-1);orig=C.copy();x,y,z=np.asarray(m.xyz,dtype=np.longdouble).T
 modes=[(1,.06,x+.4*y*z),(2,.04,y-.3*x*z),(3,.7,z+.25*y*x),(4,.15,x*y+.3*z)]
 for j,amp,f in modes:
  # For layers, center per-layer stocks separately. Each species and every cell total unchanged.
  for k in range(S.shape[1] if S.ndim==2 else 1):
   v=C[:,k,:] if S.ndim==2 else C;w=v[:,j]*m.area;assert w.sum()>0
   mode=f-np.sum(w*f,dtype=np.longdouble)/np.sum(w,dtype=np.longdouble);mode=mode/np.max(abs(mode));delta=amp*mode*v[:,j];v[:,j]+=delta;v[:,0]-=delta
 assert C.min()>=0 and np.max(abs(C.sum(-1)-S)/S)<1e-14 and np.max(abs(stock(C,m)-stock(orig,m))/np.maximum(1,stock(orig,m)))<1e-14
 return C

def diagnostic(C,pressure):
 S=C.sum(-1);n=C/M;mol=n.sum(-1);x=n/mol[...,None];mm=S/mol;pp=np.asarray(pressure,dtype=np.longdouble)[...,None]*x
 return dict(x=x,meanM=mm,R=Rg/mm,pp=pp,weightPa=g*C)
def pp2(C):
 s=C.sum(-1);press=np.column_stack((g*s.sum(1),g*s[:,1]));return diagnostic(C,press)
def stats(m,C0,C,s0,sn,u,T,z,extra):
 if C.ndim==3:d0=pp2(C0);d=pp2(C)
 else:d0=diagnostic(C0,g*s0);d=diagnostic(C,g*sn)
 a=stock(C0,m);b=stock(C,m);rel=float(np.max(abs(a-b)/np.maximum(1,a)));assert rel<1e-12 and np.min(C)>=0
 return dict(initialSpeciesKg=np.asarray(a,float).tolist(),finalSpeciesKg=np.asarray(b,float).tolist(),speciesRelativeResidual=rel,initialO2MoleRange=np.asarray([d0['x'][...,3].min(),d0['x'][...,3].max()],float).tolist(),finalO2MoleRange=np.asarray([d['x'][...,3].min(),d['x'][...,3].max()],float).tolist(),O2PartialPaRange=np.asarray([d['pp'][...,3].min(),d['pp'][...,3].max()],float).tolist(),RdDiagnosticRange=np.asarray([d['R'].min(),d['R'].max()],float).tolist(),maxCompositionChange=float(np.max(abs(d['x']-d0['x']))),oxygenMoleChangeMax=float(np.max(abs(d['x'][...,3]-d0['x'][...,3]))),otherExactlyZero=bool(np.all(C[...,5]==0)),windRMS=float(np.sqrt(m.area@np.sum(u.reshape(m.n,-1)**2,axis=1)/m.area.sum())),**extra),dict(C0=np.asarray(C0,float),C=np.asarray(C,float),sigma0=s0,sigma=sn,u=u,T=T,z=z,area=m.area,xyz=m.xyz,edges=np.column_stack((m.l,m.r)),x=np.asarray(d['x'],float),pp=np.asarray(d['pp'],float),weightPa=np.asarray(d['weightPa'],float),Rdiag=np.asarray(d['R'],float))
def velocity(m,U):
 c,e,n=q84.basis(m);return U*(.7*c[:,None]*e+.2*m.xyz[:,0,None]*n)
def q37case(i,mode,seconds,U=0.,eps=.006):
 m,r,X,kg=source(i);p=q37.Parameters(R=r['Rd'],g=g);s=X['sigma'].copy();z=X['zEff'].copy();T0=r['T'];u0=velocity(m,U)
 if mode in ('density','moving','moving_heterogeneous'):
  f=m.xyz[:,0]+.4*m.xyz[:,1]*m.xyz[:,2];s*=1+eps*f;s*=r['dryMassKg']/(m.area@s)
 C=s[:,None]*X['massFraction'];assert np.max(abs(stock(C,m)-kg*m.area.sum())/np.maximum(1,kg*m.area.sum()))<1e-12
 if mode=='moving_heterogeneous':C=perturb(C,m)
 elif mode not in ('rest','density','moving'):raise ValueError(mode)
 C0=C.copy();q=q37.state(s,T0,m,p,u0,z);F1=[];F2=[];S1=[];SN=[];dt=[];st=[];defect=0.
 def callback(**k):
  nonlocal C,defect
  C,Q1,Q2,a=ssp(C,k['old_sigma'],k['mass_flux1'],k['mass_flux2'],k['dt'],m,k['stage1_sigma'],k['final_sigma']);F1.append(k['mass_flux1'].copy());F2.append(k['mass_flux2'].copy());S1.append(k['stage1_sigma'].copy());SN.append(k['final_sigma'].copy());dt.append(k['dt']);st.append(list(a.values()))
 out,info=q37.run(q,z,m,p,seconds,axial=True,on_flux=callback);reference,ref=q37.run(q,z,m,p,seconds,axial=True);assert np.array_equal(out,reference) and info==ref
 sn,u,T,_=q37.vars(out,p,z);homo=mode!='moving_heterogeneous';drift=float(np.max(abs(C/sn[:,None]-X['massFraction']))) if homo else None
 if homo:assert drift<1e-13
 extra=dict(driver='Q37 accepted SSPRK2 face',age=r['age'],mode=mode,seconds=seconds,U=U,stages=2*len(dt),passiveDryParity=True,homogeneousMassFractionError=drift,frozenR=p.R,frozenCp=p.cp,fluxDiagnosticsMax=dict(zip(('donor','closure','massErr','faceErr'),np.asarray(st).max(0).tolist())),sourceCanonicalSpeciesResidual=float(np.max(abs(stock(C0,m)-kg*m.area.sum())/np.maximum(1,kg*m.area.sum()))),dry=info)
 a,b=stats(m,C0,C,s,sn,u,T,z,extra);b.update(initial=q,final=out,F1=np.array(F1),F2=np.array(F2),stage1=np.array(S1),sigmaSteps=np.array(SN),dt=np.array(dt))
 # Exact overlap with archived Q103 matched rest and current density perturb controls.
 if seconds==600 and U==0 and (mode=='rest' or (mode=='density' and i==8)):
  idx=0 if mode=='rest' else 4
  with np.load(D/'Q-103'/f'run-{i}-{idx}.npz') as f:a['Q103ExactStateParity']=bool(np.array_equal(out,f['final']) and np.array_equal(q,f['initial']));assert a['Q103ExactStateParity']
 return a,b

def q84case(i,mode,seconds,step=100.,U=0.):
 m,r,X,kg=source(i);s_total=X['sigma'].copy();upper=.35*min(s_total);s=np.column_stack((s_total-upper,np.full(m.n,upper)));T0=np.full((m.n,2),r['T']);z0=X['zEff'].copy()
 # Q84 has fixed R, unlike Q103; rescale effective reference heights to maintain exact isothermal balance at unchanged sigma. Q103 literal effective heights mismatched deliberately as a separate test.
 z=z0*q84.R/r['Rd'] if mode!='mismatch' else z0.copy();u0=np.stack((velocity(m,U),velocity(m,-.6*U)),axis=1)
 C=s[:,:,None]*X['massFraction'];assert np.max(abs(stock(C,m).sum(0)-kg*m.area.sum())/np.maximum(1,kg*m.area.sum()))<1e-12
 if mode=='moving_heterogeneous':C=perturb(C,m)
 elif mode not in ('rest','moving','mismatch'):raise ValueError(mode)
 C0=C.copy();s0=s.copy();T=T0.copy();u=u0.copy();t=0.;F=[];SN=[];dt=[];st=[];torque=[]
 while t<seconds:
  h=min(step,seconds-t);sn,T,u,d=q84.step(s,T,u,z,m,h);C,Q,a=split_once(C,s,d['F'],h,m,sn);F.append(d['F'].copy());SN.append(sn.copy());dt.append(h);st.append(list(a.values()));torque.append(d['torque']);s=sn;t+=h
 ref,init,end=q84.run(m,z,s0,T0,u0,seconds,step);assert np.array_equal(q84.state(s,T,u),end) and np.array_equal(q84.state(s0,T0,u0),init)
 homo=mode!='moving_heterogeneous';drift=float(np.max(abs(C/s[:,:,None]-X['massFraction']))) if homo else None
 if homo:assert drift<1e-13
 extra=dict(driver='Q84 accepted rotating two-layer face',age=r['age'],mode=mode,seconds=seconds,U=U,steps=len(dt),passiveDryParity=True,homogeneousMassFractionError=drift,frozenR=q84.R,frozenCp=q84.CP,fluxDiagnosticsMax=dict(zip(('donor','closure','massErr','faceErr'),np.asarray(st).max(0).tolist())),sourceCanonicalSpeciesResidual=float(np.max(abs(stock(C0,m).sum(0)-kg*m.area.sum())/np.maximum(1,kg*m.area.sum()))),maxReferenceHeightChange=float(np.max(abs(z-z0))),dry=ref)
 out,ar=stats(m,C0,C,s0,s,u,T,z,extra);ar.update(F1=np.array(F),sigmaSteps=np.array(SN),dt=np.array(dt),initial=q84.state(s0,T0,u0),final=q84.state(s,T,u),zQ103=z0,torque=np.asarray(torque,float));return out,ar

def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def save(name,ar):
 f=P/(name+'.npz');
 with zipfile.ZipFile(f,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(ar.items()):
   x=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(x));b=io.BytesIO();np.save(b,x,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert f.stat().st_size<800000
 return dict(name=f.name,size=f.stat().st_size,sha256=sha(f))
def main():
 configs=[('one_genesis_rest','q37',0,'rest',600.,0.),('one_current_rest','q37',8,'rest',600.,0.),('one_current_density','q37',8,'density',600.,0.),('one_current_homo_move','q37',8,'moving',1800.,20.),('one_current_hetero_move','q37',8,'moving_heterogeneous',1800.,20.),('two_genesis_rest','q84',0,'rest',600.,0.),('two_current_rest','q84',8,'rest',600.,0.),('two_current_homo_move','q84',8,'moving',1800.,20.),('two_current_hetero_move','q84',8,'moving_heterogeneous',1800.,20.),('two_current_mismatch','q84',8,'mismatch',600.,0.),('two_genesis_mismatch','q84',0,'mismatch',600.,0.)]
 results=[]
 for n,driver,i,mode,seconds,U in configs:
  r,ar=(q37case if driver=='q37' else q84case)(i,mode,seconds,U=U);r['name']=n;r['archive']=save(n,ar);results.append(r);print(n,r['speciesRelativeResidual'],r['windRMS'],r['oxygenMoleChangeMax'],r.get('Q103ExactStateParity'),flush=True);(P/'partial.json').write_text(json.dumps(results,indent=2,allow_nan=False))
 out=dict(scope='read-only actual IX dry stocks, conservative passive common face species Q37/Q84; no variable-mix EOS feedback or live IX',species=species,molarMassKgMol=M.tolist(),cases=results,sourceSha={str(f.relative_to(D)):sha(f) for f in [D/'Q-103/model.py',D/'Q-103/results.json',D/'Q-103/snapshots.json',D/'Q-103/input-0.npz',D/'Q-103/input-8.npz',D/'Q-103/geometry.npz',D/'Q-37/core/thermo.py',D/'Q-84/experiment.py',D/'Q-78/experiment.py',D/'Q-73/experiment.py',Path(__file__)]});(P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False));(P/'partial.json').unlink(missing_ok=True)
if __name__=='__main__':main()
