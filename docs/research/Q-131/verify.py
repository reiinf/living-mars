"""Independent observation quadrature / Q14 Mie / actual model archive and stock audit."""
from pathlib import Path
import math,json,hashlib,subprocess,tempfile,gzip,sys
import numpy as np
import model as m
P=m.P;D=m.D;N=0;worst={}
def check(a,msg):
 global N;N+=1
 if not a:raise AssertionError(msg)
def err(a,b,label,tol):
 d=float(np.max(abs(np.asarray(a)-np.asarray(b))));worst[label]=max(d,worst.get(label,0.));check(d<tol,label+': '+str(d));return d
def book(q,s,z,xyz,R,omega):
 q=np.asarray(q,np.longdouble).reshape(2,8);s=np.asarray(s,np.longdouble).reshape(4);xyz=np.asarray(xyz,np.longdouble);d=np.sum(q[:,0]-q[:,5]);w=np.sum(q[:,5])+s[0]
 E=np.sum(q[:,4])+s[1]+s[2]+np.longdouble('3.71')*np.longdouble(z)*(d+w)
 J=np.longdouble(R)*np.cross(xyz,q[:,1:4])[:,2].sum()+np.longdouble(omega)*np.longdouble(R)**2*(xyz[0]**2+xyz[1]**2)*(q[:,0].sum()+s[0])+s[3]
 return np.array([d,w,E,J])
def main():
 x=json.loads((P/'results.json').read_text());check(m.sha(P/'measurements.npz')==x['obsSha'],'observational snapshot')
 for p,h in x['sourceSha'].items():check(m.sha(D/p)==h,'exact source '+p)
 check(m.sha(P/'model.py')==x['modelSha'],'model hash')
 o=np.load(P/'measurements.npz');metadata=o['metadata'];segments=o['segments'];mom=o['moments'];opt=o['optical'];seen=set();q15={i['index']:i for i in json.load(gzip.open(D/'Q-15/clouds/mcs.json.gz','rt'))['eligibleProfiles']}
 # Independent integration of piecewise-linear extinction and T,z/log-p
 # using Gauss quadrature and per-profile pressure splitting oracle.
 t,w=np.polynomial.legendre.leggauss(7);t=(t+1)/2;w=w/2
 masses=np.load(P/'diagnosis.npz')['observedMass'];tg=np.load(P/'diagnosis.npz')['temperatureGrid'];kg=np.load(P/'diagnosis.npz')['kappaGrid']
 for i,row in enumerate(metadata):
  id=int(row[0]);check(id in q15 and id not in seen,'Q15 selected raw ID');seen.add(id);a=segments[segments[:,0]==id];l=a[:,1:7];r=a[:,7:]
  z=l[:,5,None]*(1-t)+r[:,5,None]*t;T=l[:,1,None]*(1-t)+r[:,1,None]*t;logp=np.log(l[:,0,None])*(1-t)+np.log(r[:,0,None])*t;A=(l[:,3,None]*(1-t)+r[:,3,None]*t)*w*(r[:,5]-l[:,5])[:,None]
  tau=A.sum();check(tau>0,'finite positive retrieved opacity');err(tau,sum(q15[id]['tauIR11p9Retrieved']),'Q15 exact integrated tau',3e-15);err(row[7],q15[id]['tauIR11p9Published'],'Q15 column tau',1e-14)
  err((A*T).sum()/tau,mom[i,2],'T integral independent',1e-10);err((A*z).sum()/tau,mom[i,5],'z integral independent',1e-11);err(np.exp((A*logp).sum()/tau),mom[i,6],'pressure integral independent',1e-9);valid=(np.minimum(l[:,1],r[:,1])>=140)&(np.maximum(l[:,1],r[:,1])<=210);err(A[valid].sum()/tau,masses[i,1],'laboratory support fraction',1e-12)
  for j,k in enumerate(kg):
   inv=np.interp(T[valid],tg,k);calc=(A[valid]/inv).sum()
   err(calc,masses[i,3+j],'mass quadrature absolute',3e-8)
 # Independent Q14 Riccati-Bessel recurrence with inward logarithmic derivative;
 # compile in temp only, no edits to parent input. Test all lab temperatures and radii.
 with tempfile.TemporaryDirectory() as td0:
  td=Path(td0);p=td/'r.cpp';exe=td/'r'
  p.write_text('#define main q14_main\n#include "mie.cpp"\n#undef main\nint main(){double x,n,k;std::cout<<std::setprecision(17);while(std::cin>>x>>n>>k){auto r=mie(x,C(n,k));std::cout<<r.e<<" "<<r.a<<"\\n";}}\n')
  subprocess.run(['g++','-O2','-std=c++17','-I',str(D/'Q-14/ice'),str(p),'-o',str(exe)],check=True,capture_output=True)
  inp=''.join(f'{2*math.pi*r[1]/m.LAM:.17g} {r[2]:.17g} {r[4]:.17g}\n' for r in opt)
  q=np.loadtxt(subprocess.check_output([str(exe)],input=inp.encode()).splitlines());err(q,opt[:,6:8],'independent Q14 Mie E/A',2e-10)
 # Mie-T interpolation must not pretend to extrapolate; actual mid-grid test.
 rng=np.random.default_rng(131)
 for _ in range(90):
  j=int(rng.integers(len(m.RADII)));T=float(rng.uniform(140,210));v=m.kappa(T,m.RADII[j]);p=np.interp(T,tg,kg[j]);err(v/p,1.,'K(T) fine-grid relative',3e-6)
 for T in (139.9,210.1):
  try:m.kappa(T,3.)
  except ValueError:check(True,'lab fail closed')
  else:raise AssertionError('lab extrapolation')
 X=np.load(P/'diagnosis.npz')['modelRows'];col={k:3+i for i,k in enumerate(x['columns'])};mesh,zall,*_=m.Q.inputs()
 for n,row in enumerate(X):
  si,i,j=map(int,row[:3]);p,k,T=x['sourceRows'][si]
  with np.load(D/p) as f:
   Q=f[k] if i==-1 else f[k][i];z=float(f['z'][i]) if i>=0 and 'z' in f else float(zall[j])
  I=np.maximum(Q[:,5]-Q[:,6]-Q[:,7],0);err(I.sum(),row[col['iceTotalKgM2']],'source finite ice',1e-12);err(3*2.5*I.sum()/(4*917*4e-6),row[col['Q125SWtau4um']],'source SW tau',1e-9);err(3.71*Q[:,0].sum(),row[col['PsPa']],'source pressure',1e-9)
  err(I.sum()*x['observationalSample']['sampleKappaMin'],row[col['coldLabProxyMin843']],'frozen cold lab size stress',1e-10)
  err(I.sum()/x['observationalSample']['massStressBound'],row[col['massToSampleUpperStressRatio']],'sample stress ratio',1e-8)
  # Strict no false empirical assignment when any contextual condition rejected.
  check(not all(bool(row[col[k]]) for k in ('gate_Ls','gate_Ps','gate_T','gate_z','gate_pcent','gate_tau3um','gate_group')),'no all-modern-supported row')
  temp=np.array([row[col['T_lower']],row[col['T_upper']]]);valid=np.all((temp[I>0]>=140-1e-10)&(temp[I>0]<=210+1e-10));check(bool(row[col['actualTLabSupported']])==bool(valid),'actual-T optical gate')
  if not valid:
   check(all(row[col[f'actualTtau843r{r}']]==-1 for r in m.RADII),'no out-of-lab extrapolation')
  else:
   for r in m.RADII:
    rr=sum(float(I[jj])*m.kappa(float(temp[jj]),r) for jj in (0,1) if I[jj]>0);err(rr,row[col[f'actualTtau843r{r}']],'actual-T 843 mass opacity',1e-9)
 # Actual finite column local trajectories, independent cumulative energy/J, phase and W.
 for c in x['cases']:
  if c['status']!='complete':continue
  p=P/c['archive']['name'];check(m.sha(p)==c['archive']['sha256'],'archive case hash')
  with np.load(p) as f:
   Q=f['q'];S=f['s'];rows=f['rows'];z=f['z'][0]
   with np.load(D/'Q-120/seeded10800_dt100-cumulative.npz') as raw:
    check(np.array_equal(Q[0,0],raw['final_q'][c['j']]) and np.array_equal(S[0,0],raw['final_s'][c['j']]),'opening finite bank bytes')
   B0=book(Q[0],S[0],z,mesh.xyz[c['j']],mesh.radius,m.q114.OMEGA);net=0
   for q,s,r in zip(Q[1:],S[1:],rows):
    net+=r[9]-r[10];d=book(q,s,z,mesh.xyz[c['j']],mesh.radius,m.q114.OMEGA)-B0;d[2]-=net
    err(d[:2],0.,'finite dry/water independent',1e-8);err(d[2],0.,'finite H+KE+terrain',1e-3);err(d[3],0.,'finite axial independent',.03)
 # New actual heldout cell and non-divisible interval, no fit.
 p='Q-120/seeded10800_dt100-cumulative.npz'
 with np.load(D/p) as f:
  candidates=np.flatnonzero(f['final_species'][:,:,2].sum(1)>0);j=int(candidates[len(candidates)//2]);q=f['final_q'][j:j+1];s=f['final_s'][j:j+1]
  # actual Q83 Sun at 10800s start, two 73s then 29s, no resetting day.
  rec=[m.q125.q119.forcing_at(t,h) for t,h in [(10800.,73.),(10873.,73.),(10946.,29.)]]
  R,S,flows,A,*_=m.local_run(q,s,zall[j:j+1],m.localmesh(mesh,j),rec,2.4e-6,True)
  d=book(R,S,zall[j],mesh.xyz[j],mesh.radius,m.q114.OMEGA)-book(q,s,zall[j],mesh.xyz[j],mesh.radius,m.q114.OMEGA);d[2]-=flows[-2]-flows[-1]
  err(d[:2],0.,'heldout finite water/dry',1e-8);err(d[2],0.,'heldout finite energy',1e-3);err(d[3],0.,'heldout finite J',.03)
  heldout=dict(j=j,r=2.4e-6,seconds=175,ledger=np.asarray(d,float).tolist(),flows=dict(zip(m.FLOW,flows.tolist())),initialIce=m.Ice(q[0]).tolist(),finalIce=m.Ice(R[0]).tolist())
 out=dict(checks=N,worstAbsolute=worst,heldout=heldout,sourceSha={'Q-14/ice/mie.cpp':m.sha(D/'Q-14/ice/mie.cpp')},verifySha=m.sha(Path(__file__)))
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(N,worst,heldout,flush=True)
if __name__=='__main__':main()
