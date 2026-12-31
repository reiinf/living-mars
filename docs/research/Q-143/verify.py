"""Independent archived-state, conservation, optical and drag diagnostics QA."""
from pathlib import Path
import json,math,numpy as np
import model as m
P=m.P;D=m.D;R=json.load(open(P/'results.json'));Z=np.load(P/'states.npz');Q=np.load(D/'Q-137/states.npz');qr=json.load(open(D/'Q-137/results.json'));p=m.p;th=m.micro.th;checks=0;worst={}
def ck(v,name):
 global checks
 checks+=np.size(v);assert np.all(v),name
def err(k,v):worst[k]=max(worst.get(k,0.),float(np.max(abs(v))) if np.size(v) else 0.)
for src,h in R['sourceSHA'].items():ck(m.sha(D/src)==h,'pinned source')
for row in Z['natural']:
 i,j,l=map(int,row[:3]);f=D/'Q-132'/(['held-stage1','pericold-stage1','held-stage6','pericold-stage6'][i]+'.npz');a=np.load(f);q=a['post_q'][j];I=q[l,5]-q[l,6]-q[l,7];ck(I==row[3],'actual Q132 ice');ck(a['post_T'][j,l]==row[4],'Q132 temperature');ck(abs(row[5]-p.g*(q[:,0].sum() if l==0 else q[l,0]))<1e-10,'overburden');ck(abs(row[6:]*4*math.pi/3*917*(np.array([4e-6,1e-6,35e-6])**3-.8e-6**3)-I)<1e-14,'required count only')
for row in Z['diagnosis']:
 i,j=map(int,row[:2]);src=Q[qr['cases'][i]['key']][j];ck(np.array_equal(row[2:7],src[[0,2,3,5,8]]),'exact Q137 source');T,I,N,r,Pa=row[3:8];ck(abs(N*4*math.pi/3*917*(r**3-.8e-6**3)-I)<1e-12,'mantle conservation')
 if row[8]>=0:
  # Independent explicit Stokes+Cunningham using the primary NIST viscosity evaluated in Q107.
  mu=m.q114.q107.viscosity(T);Rco2=8.3144598/.0440095;rho=Pa/(Rco2*T);Kn=mu/Pa*math.sqrt(math.pi*Rco2*T/2)/r;v=2*p.g*(917-rho)*r*r/(9*mu)*(1+Kn*(1.246+.42*math.exp(-.87/Kn)));ck(abs(v-row[8])<1e-13,'drag parity');ck(2*r*rho*v/mu<=.3,'creeping guard')
 else:
  try:m.q114.q107.drag(T,Pa,r)
  except ValueError:ck(True,'drag reject')
  else:raise AssertionError('unsupported drag incorrectly rejected')
 if 140<=T<=210 and 1e-6<=r<=4e-6:
  # Existing independently verified Q131 extinction/absorption/scattering implementation.
  n,k=[np.interp(T,m.TN,m.ri[:,i]) for i in [1,3]];E,A,S=m.obs.mie(r*1e6,n,k);ck(abs(row[9]-N*math.pi*r*r*E)<1e-12,'Q131 direct cross section');ck(abs(row[10]-A/E)<1e-12,'absorption ratio');ck(abs(row[11]-S/E)<1e-12,'scattering ratio');ck(abs(row[13:16].sum()-1)<1e-12,'Q125 passive RTE');ck((row[13:16]>=0)&(row[13:16]<=1),'positive RTE');ck(abs(row[16]-(.8e-6/r)**3)<1e-12,'core fraction')
 else:ck(row[9:]==-1,'strict optics reject')
mesh,zs,*_=m.q114.q101.inputs()
for c in R['cases']:
 key=c['name'];q=Z[key+'_q'];s=Z[key+'_s'];N=Z[key+'_N'];U=Z[key+'_U'];h=Z[key+'_hist'];f=Z[key+'_flow'];rr=Z[key+'_res'];O=Z[key+'_optics'];j=c['cell'];z=zs[j];x=mesh.xyz[j];a=np.load(D/c['sourcePath']);base=a['post_q'][j];row=Q[c['key']][c['sourceRow']];ck(np.array_equal(q[0,0],base[0]),'exact lower opening');ck(np.array_equal(s[0],a['post_s'][j]),'exact ground opening');ck(np.array_equal(q[0,1,[0,1,2,3,5,7]],base[1,[0,1,2,3,5,7]]),'actual upper conserved stocks');ck(q[0,1,6]==row[4] and h[0,10]==row[5] and h[0,12]==row[6],'exact micro inherited phase/count');ck(abs(q[0,1,4]-.5*np.dot(base[1,1:4],base[1,1:4])/base[1,0]-row[1])<3e-8,'exact micro H')
 I=q[:,:,5]-q[:,:,6]-q[:,:,7];D0=q[:,:,0]-q[:,:,5];V=q[:,:,6];ck(I>=-1e-12,'ice positive');ck(V>=0,'V positive');ck(N>=0,'N positive');ck(U>=0,'unused positive');ck(s[:,0]>=0,'finite ground');ck(abs(I-h[:,7:9])<1e-12,'ice history');ck(abs(N-h[:,9:11])<1e-8,'population history');ck(abs(U-h[:,11:13])<1e-8,'unused history');ck(abs((D0.sum(axis=1)-D0[0].sum()))<1e-8,'dry');water=q[:,:,5].sum(axis=1)+s[:,0];ck(abs(water-water[0])<1e-9,'water');energy=q[:,:,4].sum(axis=1)+s[:,1]+s[:,2]+p.g*z*(q[:,:,0].sum(axis=1)+s[:,0]);ck(abs(energy-energy[0])<1e-5,'energy');J=mesh.radius*np.sum(np.cross(x,q[:,:,1:4])[:,:,2],axis=1)+m.q114.OMEGA*mesh.radius**2*np.sum(x[:2]**2)*(q[:,:,0].sum(axis=1)+s[:,0])+s[:,3];ck(abs(J-J[0])<.02,'absolute axial');counts=N.sum(axis=1)+U.sum(axis=1)+h[:,-1];ck(abs(counts-counts[0])<1e-4,'nuclei count');err('waterKgM2',water-water[0]);err('energyJm2',energy-energy[0]);err('angularAbs',J-J[0]);err('countM2',counts-counts[0]);err('dryKgM2',D0.sum(axis=1)-D0[0].sum())
 T=h[:,1:3];u=q[:,:,1:4]/q[:,:,0,None];H=q[:,:,4]-.5*q[:,:,0]*np.sum(u*u,axis=2);HH=p.cp*D0*T+V*th.phase_enthalpy(T,'vapour',p)+np.maximum(I,0)*th.phase_enthalpy(T,'ice',p);ck(abs(H-HH)<2e-6,'Q45 independent enthalpy');err('enthalpy',H-HH)
 ck(abs(4*math.pi/3*917*N*(np.maximum(h[:,5:7],.8e-6)**3-.8e-6**3)-I)<1e-12,'cohort radius');ck(np.all(h[:,0]<=c['seconds']),'time in scope');ck(h[-1,0]==c['accepted'],'accepted time')
 if len(f):
  # Independent finite phase and movement budget for each species/ground/count.
  expected=f[:,1:3]+f[:,3:5]+np.column_stack((f[:,11]-f[:,5],-f[:,11]));ck(abs(np.diff(I,axis=0)-expected)<1e-11,'ice local transfers');ck(abs(np.diff(s[:,0])-f[:,5]-f[:,-2])<1e-12,'ground ice+vapour');ck(abs(np.diff(h[:,-1])-f[:,6])<1e-8,'ground particle count');ck(abs(np.diff(N+U,axis=0)-np.column_stack((f[:,12]-f[:,6],-f[:,12])))<1e-5,'layer count transfer');ck(f[:,[5,6,11,12]]>=0,'positive fall packets');ck(f[:,[9,15]]>=0,'nonnegative Re');ck(f[:,[9,15]]<=.3,'Re <= .3')
  if not c['fall']:ck(f[:,[5,6,11,12]]==0,'matched no fall')
  err('phaseLedger',np.diff(I,axis=0)-expected)
 for i in range(len(h)):
  for l in range(2):
   t,r,ii,n=h[i,1+l],h[i,5+l],h[i,7+l],N[i,l];oo=O[i,l]
   if ii==0:ck(oo[0]==0 and oo[4]==1,'exact clear')
   elif not (n>0 and 140<=t<=210 and 1e-6<=r<=4e-6):ck(oo==-1,'no unsupported optics')
   else:ck(oo[0]>0 and abs(sum(oo[4:7])-1)<1e-12,'valid passive optics')
# Independently recover the phase-function moment by angular integration rather than coefficient recurrence.
from scipy.special import spherical_jn as jn,spherical_yn as yn
nodes,weights=np.polynomial.legendre.leggauss(80)
positive=Z['diagnosis'][Z['diagnosis'][:,9]>0]
for row in positive[np.linspace(0,len(positive)-1,7,dtype=int)]:
 T,r=row[3],row[6];n,k=[np.interp(T,m.TN,m.ri[:,i]) for i in [1,3]];x=2*math.pi*r*1e6/m.obs.LAM;idx=np.arange(1,math.ceil(x+4*x**(1/3)+2)+1);mr=complex(n,k)
 ps=x*jn(idx,x);pd=jn(idx,x)+x*jn(idx,x,True);js=mr*x*jn(idx,mr*x);jd=jn(idx,mr*x)+mr*x*jn(idx,mr*x,True);xi=x*(jn(idx,x)+1j*yn(idx,x));xd=jn(idx,x)+1j*yn(idx,x)+x*(jn(idx,x,True)+1j*yn(idx,x,True));aa=(mr*js*pd-ps*jd)/(mr*js*xd-xi*jd);bb=(js*pd-mr*ps*jd)/(js*xd-mr*xi*jd)
 prev=np.zeros_like(nodes);pi=np.ones_like(nodes);S1=np.zeros_like(nodes,dtype=complex);S2=S1.copy()
 for n,a,b in zip(idx,aa,bb):
  tau=n*nodes*pi-(n+1)*prev;factor=(2*n+1)/(n*(n+1));S1+=factor*(a*pi+b*tau);S2+=factor*(a*tau+b*pi);prev,pi=pi,(2*n+1)/n*nodes*pi-(n+1)/n*prev
 intensity=abs(S1)**2+abs(S2)**2;g=float(weights@(nodes*intensity)/(weights@intensity));ck(abs(g-row[12])<1e-12,'independent angular quadrature asymmetry');err('gAngular',g-row[12])
# strict no-clamp API rejection, independently chosen heldout actual intermediate archive row case.
for T,r in [(210.0001,2e-6),(200.,4.0001e-6),(139.9999,2e-6),(200.,.9999e-6)]:
 try:m.mie(T,r)
 except ValueError:ck(True,'strict boundary')
 else:raise AssertionError('optical clamping')
(P/'verification.json').write_text(json.dumps(dict(status='PASS',checks=int(checks),maxResidual=worst),indent=2)+'\n');print(checks,worst)
