"""Independent force/root, source, finite ice/particle/water/energy checks."""
from pathlib import Path
import json,math,numpy as np
from scipy.optimize import brentq
import model as m
P=m.P;D=m.D;J=json.load(open(P/'results.json'));Z=np.load(P/'states.npz');Q=m.Q;p=Q.p;checks=0;worst={}
def ck(v,name):
 global checks
 checks+=np.size(v);assert np.all(v),name
def err(k,v):worst[k]=max(worst.get(k,0.),float(np.max(abs(v))) if np.size(v) else 0.)
for src,h in J['sourceHashes'].items():ck(m.sha(D/src)==h,'pinned source')
# Independent root in force units, distinct from normalized velocity equation.
def reference(T,P,r,oseen=False):
 mu=m.vmu(T);rho=P/(m.RCO2*T);d=2*r;Kn=mu*math.sqrt(math.pi*m.RCO2*T/2)/(P*d);C=1+2.514*Kn+.8*Kn*math.exp(-.55/Kn);Fg=math.pi*d**3/6*(917-rho)*m.g
 def F(v):
  Re=rho*d*v/mu;factor=1+3*Re/16 if oseen else 1+.15*Re**.687
  return 3*math.pi*mu*d*v*factor/C-Fg
 v=brentq(F,0,Fg*C/(3*math.pi*mu*d),xtol=1e-20,rtol=1e-14);Re=rho*d*v/mu;M=v/math.sqrt(1.3*m.RCO2*T)
 return v,Re,M,Kn,F(v)/Fg
# Exact algebraic creeping / continuum limits, monotone resistance. Oseen analytic quadratic.
for kn in [0.,1e-8,.001,.1,1.]:
 C=1+kn*(2.514+(.8*math.exp(-.55/kn) if kn else 0.));ck(m.mobility(0,kn)==C,'exact Stokes slip limit');last=C
 for z in [1e-10,1e-5,.01,.1,1.,10.,100.]:
  f=m.mobility(z,kn);ck(0<f<=last,'positive monotone finite Re mobility');ck(abs(f*(1+.15*(z*f)**.687)/C-1)<2e-13,'normalized force balance');last=f
  fo=m.mobility(z,kn,'oseen');ck(abs(fo*(1+3*z*fo/16)/C-1)<1e-13,'Oseen quadratic')
ck(m.mobility(0,0)==1,'exact no-slip Stokes limit')
qa=np.load(D/'Q-143/states.npz');diag=Z['diagnosis'];ck(len(diag)==len(qa['diagnosis']),'all prior rows')
for row in diag:
 i=int(row[1]);src=qa['diagnosis'][i];T,Pa,r=row[2:5];ck(np.array_equal([T,Pa,r],src[[3,7,6]]),'exact Q143 row T,P,r');v,Re,M,K,force=reference(T,Pa,r)
 allowed=155<=T<=310 and 20<=Pa<=20000 and r>=.1e-6 and K<=1 and Re<=10 and M<=.01
 if allowed:
  ck(abs(v-row[7])<1e-10 and abs(Re-row[8])<1e-9 and abs(M-row[9])<1e-12 and abs(K-row[10])<1e-12,'independent terminal root');err('velocityMps',v-row[7]);err('terminalRelativeForce',force);ck(abs(row[12])<2e-13,'archived force closure');ck(row[11]>0,'positive relaxation timescale')
 else:ck(row[7:13]==-1,'strict dimensionless rejection')
 if row[5]>=0:ck(abs(m.legacy(T,Pa,r)['v']-row[5])<1e-15,'unchanged Q107 overlap')
 if row[13]>=0:
  o=reference(T,Pa,r,True);ck(abs(o[0]-row[13])<1e-12,'independent Oseen')
for c in J['failures']:
 T,Pa,r=c['values'][:3];v,Re,M,K,f=reference(T,Pa,r);ck(r>35e-6 and c['values'][3]==-1 and v>0,'former radius-only failure');ck(abs(v-c['values'][5])<1e-12,'candidate root');ck(Re<.4 and K<.01,'near continuum candidate')
mesh,zs,*_=Q.q114.q101.inputs();q137=np.load(D/'Q-137/states.npz');J137=json.load(open(D/'Q-137/results.json'))
for c in J['cases']:
 key=c['key'];name=c['name'];cell=c['cell'];q=Z[key+'_q'];s=Z[key+'_s'];N=Z[key+'_N'];U=Z[key+'_U'];H=Z[key+'_hist'];F=Z[key+'_flow'];rr=Z[key+'_res'];x=mesh.xyz[cell];z=zs[cell]
 if c['source'].startswith('Q-145'):
  a=np.load(D/c['source']);ck(np.array_equal(q[0],a['q'][cell]),'Q145 exact accepted q');ck(np.array_equal(s[0],a['s'][cell]),'Q145 exact ground');ck(np.array_equal(N[0],a['N'][cell,:,2]),'Q145 exact active');ck(np.array_equal(U[0],a['N'][cell,:,:2].sum(axis=1)),'Q145 finite unused');ck(c['initialNg']==a['Ng'][cell],'actual absolute ground count')
 elif c['source']=='Q-143/states.npz':
  for field,A in [('q',q),('s',s),('N',N),('U',U)]:ck(np.array_equal(A[0],qa[name+'_'+field][0]),'exact Q143 original')
 else:
  case=next(z0 for z0 in J137['cases'] if z0['key']==name);op=q137['openings'][case['index']];f,j,l=map(int,op[:3]);a=np.load(D/str(q137['names'][f]));ck(j==cell and np.array_equal(q[0,l],q137[name+'_qfinal']),'exact Q137 endpoint');ck(np.array_equal(q[0,1-l],a['post_q'][cell,1-l]),'exact untouched layer');ck(np.array_equal(s[0],a['post_s'][cell]),'exact finite ground');ck(N[0,l]==q137[name][-1,5] and U[0,l]==q137[name][-1,6],'exact Q137 population')
 I=q[:,:,5]-q[:,:,6]-q[:,:,7];D0=q[:,:,0]-q[:,:,5];V=q[:,:,6];ck(I>=-1e-12,'finite ice');ck(V>=0,'finite vapor');ck(N>=0,'finite active population');ck(U>=0,'finite unused');ck(s[:,0]>=0,'finite ground stock');ck(abs(I-H[:,7:9])<1e-12,'archived ice');ck(abs(N-H[:,9:11])<1e-8,'archived N');ck(abs(U-H[:,11:13])<1e-8,'archived U');ck(abs(4*math.pi/3*917*N*(np.maximum(H[:,5:7],.8e-6)**3-.8e-6**3)-I)<1e-12,'particle size from finite mantle')
 W=q[:,:,5].sum(axis=1)+s[:,0];E=q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]);Jax=mesh.radius*np.sum(np.cross(x,q[:,:,1:4])[:,:,2],axis=1)+Q.q114.OMEGA*mesh.radius**2*np.sum(x[:2]**2)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3];Ntotal=N.sum(axis=1)+U.sum(axis=1)+H[:,-1]+c['initialNg'];ck(abs(W-W[0])<1e-9,'water');ck(abs(E-E[0])<1e-5,'column energy');ck(abs(Jax-Jax[0])<.02,'angular');ck(abs(Ntotal-Ntotal[0])<1e-4,'nuclei count');ck(abs(D0.sum(axis=1)-D0[0].sum())<1e-8,'dry');err('waterKgM2',W-W[0]);err('energyJm2',E-E[0]);err('axialAbs',Jax-Jax[0]);err('countM2',Ntotal-Ntotal[0]);err('dryKgM2',D0.sum(axis=1)-D0[0].sum())
 T=H[:,1:3];u=q[:,:,1:4]/q[:,:,0,None];Hq=q[:,:,4]-.5*q[:,:,0]*np.sum(u*u,axis=2);HH=p.cp*D0*T+V*Q.micro.th.phase_enthalpy(T,'vapour',p)+np.maximum(I,0)*Q.micro.th.phase_enthalpy(T,'ice',p);ck(abs(Hq-HH)<2e-6,'Q45 independent thermal enthalpy');err('enthalpy',Hq-HH)
 ck(H[-1,0]==c['accepted'],'accepted time');ck(abs(H[-1,-1]+c['initialNg']-c['groundNFinal'])<1e-7,'absolute ground count')
 if len(F):
  expected=F[:,1:3]+F[:,3:5]+np.column_stack((F[:,11]-F[:,5],-F[:,11]));ck(abs(np.diff(I,axis=0)-expected)<1e-11,'phase and sediment ice');ck(abs(np.diff(s[:,0])-F[:,5]-F[:,-2])<1e-12,'ground finite water');ck(abs(np.diff(H[:,-1])-F[:,6])<1e-8,'ground core count');ck(abs(np.diff(N+U,axis=0)-np.column_stack((F[:,12]-F[:,6],-F[:,12])))<1e-5,'layer N movement');ck(F[:,[5,6,11,12]]>=0,'finite positive withdrawal');ck(F[:,[9,15]]<=10,'Re guard');err('phaseLedger',np.diff(I,axis=0)-expected)
  if not c['fall']:ck(F[:,[5,6,11,12]]==0,'no-fall control')
 # Every accepted positive-ice archived state checks physical domain; legacy control only former accepted branch.
 for i in range(len(H)):
  for l in range(2):
   if I[i,l]>1e-12 and N[i,l]>0:
    if c['law']=='legacy':ck(H[i,5+l]<=35e-6,'legacy limit')
    else:
     v,re,ma,k,f=reference(T[i,l],H[i,3+l],H[i,5+l]);ck(re<=10 and ma<=.01 and k<=1,'accepted actual dimensionless')
# Distinct heldout actual Q145 last upper cell242 and nondivisible small duration with local new law.
a=np.load(D/'Q-145/heldslow-last.npz');j=242;q=a['q'][j];s=a['s'][j];N=a['N'][j,:,2];U=a['N'][j,:,:2].sum(axis=1)
with m.scoped():b,why=Q.local(q,s,N,U,zs[j],mesh.xyz[j],mesh.radius,.01,73.,19.)
ck(why is None and b['hist'][-1,0]==73.,'heldout nondivisible actual step');ck(np.max(abs(b['res']),axis=0)[1]<1e-9,'heldout water')
for T,Pa,r in [(154.,3000.,40e-6),(200.,20001.,40e-6),(200.,20.,.1e-6),(200.,10000.,.01)]:
 try:m.drag(T,Pa,r)
 except ValueError:ck(True,'strict independent reject')
 else:raise AssertionError('unsupported drag accepted')
(P/'verification.json').write_text(json.dumps(dict(status='PASS',checks=int(checks),maxResidual=worst),indent=2)+'\n');print(checks,worst)
