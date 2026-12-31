"""Independent SciPy Mie / direct source / archived column QA."""
import math,json,numpy as np
from scipy.special import spherical_jn as jn,spherical_yn as yn
import model as m
P=m.P;D=m.D;J=json.load(open(P/'results.json'));Z=np.load(P/'results.npz');checks=0;worst={}
def ck(v,name):
 global checks
 checks+=np.size(v);assert np.all(v),name
def err(k,v):worst[k]=max(worst.get(k,0.),float(np.max(abs(v))) if np.size(v) else 0.)
for src,h in J['sourceHashes'].items():ck(m.sha(D/src)==h,'pinned source')
for src,h in J['dataHashes'].items():ck(m.sha(m.CACHE/src)==h,'pinned local downloaded data cache')
# At published temperature/wavelength nodes exact reconstruction; strict gap boundaries.
for j,T in enumerate(m.TN):
 n,k=m.ri(T,m.W);ck(abs(n-m.A[:,j+1])<2e-15,'IY real original nodes');ck(abs(k-m.A[:,j+13])<2e-15,'IY imag original nodes')
for T in m.CLT:
 a=m.C[int(T)];a=a[(a[:,0]>=m.cmin)&(a[:,0]<=m.cmax)];n,k=m.ri(T,10000/a[:,0],'measured');ck(abs(n-a[:,1])<1e-10,'Clapp measured n nodes');ck(abs(k-a[:,3])<1e-10,'Clapp measured k nodes')
# independent complex Riccati-Bessel using SciPy, asymmetry integrated over angles rather than coefficient recurrence.
def exact(T,r,w,source):
 nr,ki=m.ri(T,np.array([w]),source);z=complex(nr[0],ki[0]);x=2*math.pi*r/w;v=np.arange(1,math.ceil(x+4*x**(1/3)+2)+1)
 def f(t):return t*jn(v,t),jn(v,t)+t*jn(v,t,True)
 p,pp=f(x);q,qp=f(z*x);c=x*(jn(v,x)+1j*yn(v,x));cd=jn(v,x)+1j*yn(v,x)+x*(jn(v,x,True)+1j*yn(v,x,True));a=(z*q*pp-p*qp)/(z*q*cd-c*qp);b=(q*pp-z*p*qp)/(q*cd-z*c*qp)
 E=2*np.sum((2*v+1)*(a+b).real)/x**2;S=2*np.sum((2*v+1)*(abs(a)**2+abs(b)**2))/x**2
 nodes,wt=np.polynomial.legendre.leggauss(max(80,2*len(v)+2));prev=np.zeros_like(nodes);pi=np.ones_like(nodes);S1=np.zeros_like(nodes,dtype=complex);S2=S1.copy()
 for n,aa,bb in zip(v,a,b):
  tau=n*nodes*pi-(n+1)*prev;fac=(2*n+1)/(n*(n+1));S1+=fac*(aa*pi+bb*tau);S2+=fac*(aa*tau+bb*pi);prev,pi=pi,(2*n+1)/n*nodes*pi-(n+1)/n*prev
 intensity=abs(S1)**2+abs(S2)**2;g=float(wt@(nodes*intensity)/(wt@intensity));return np.array([E,S,S*g])
for source,T,r,ws in [('compiled',180.,4.,[.45,1.3,2.7,5.,9.2,12.,22.,60.,100.,1000.]),('compiled',205.51417696267308,9.76851333571802,[.4,.7,1.5,2.5,6.,9.5,11.86,20.,35.,70.,100.,500.]),('compiled',200.,33.866,[.75,2.,4.,8.,12.,30.,70.,100.]),('compiled',195.387,56.874,[1.,5.,10.,20.,60.,90.]),('measured',205.51417696267308,9.76851333571802,[2.5,3.,6.,8.5,11.86,12.4]),('measured',180.,4.,[2.5,3.,5.,8.,12.])]:
 a=m.optical(T,r,ws,source)
 for w,out in zip(ws,a):
  ref=exact(T,r,w,source);
  ck(abs(out-ref)<2e-7,'independent exact Mie moments');err('mieMoment',out-ref)
# Tiny x Rayleigh analytical limit compared with exact SciPy, relative scatter and absorption.
for T,r,w in [(180.,.8,10000.),(205.,9.7,2e5),(200.,35.,1e6)]:
 a=m.optical(T,r,[w])[0];b=exact(T,r,w,'compiled');ck(abs(a[0]-b[0])/b[0]<5e-6,'tiny x Rayleigh extinction');ck(abs(a[1]-b[1])/b[1]<5e-6,'tiny x Rayleigh scattering');ck(abs(b[2]/b[1])<1e-6,'tiny x angular');err('rayleighRelE',(a[0]-b[0])/b[0]);err('rayleighRelS',(a[1]-b[1])/b[1])
# Source coverage and all actual cloud columns, matched 4um comparator.
for c in J['cases']:
 name=c['name'];a=np.load(D/c['sourcePath']);ck(m.sha(D/c['sourcePath'])==c['sourceSha'],'Q138 hash');q=a['q'][242];N=a['N'][242,:,2];ck(np.array_equal(q,Z[name+'_q']),'actual q exact');ck(np.array_equal(N,Z[name+'_N']),'actual N exact');ck(np.array_equal(a['s'][242],Z[name+'_s']),'actual ground exact');I=q[:,5]-q[:,6]-q[:,7];r=np.array(c['r']);ck(abs(4*math.pi/3*917*N*(np.maximum(r,.8)**3-.8**3)*1e-18-I)<1e-13,'finite coated sphere geometry');ck(abs(Z[name+'_sw'][:,0]-np.array(c['SWtau']))<1e-13,'actual optical area');ck(abs(Z[name+'_ce']-Z[name+'_cs'])>=0,'shape');ck(Z[name+'_ce']>=Z[name+'_cs'],'passive extinction');ck(Z[name+'_cs']>=0,'nonnegative scattering');ck(abs(Z[name+'_cg'])<=Z[name+'_cs'],'bounded first moment');
 for b in [Z[name+'_new'],Z[name+'_old']]:ck(abs(b[:4].sum())<1e-9,'LW energy');ck(abs(b[4:].sum()-c['S'])<1e-8,'SW energy')
 T=np.array(c['T']);t=T[np.argmax(I)];r=r[np.argmax(I)];s,b,tail=m.properties(float(t),float(r));ck(np.array_equal(b,Z[name+'_band']),'direct deterministic bands');ck(np.array_equal(s,Z[name+'_solarMoment']),'direct deterministic SW');ck(abs(Z[name+'_band']-Z[name+'_bandFine'])<2e-5,'refined band moments');ck(abs(Z[name+'_solarMoment']-Z[name+'_swFine'])<1e-3,'refined SW moments');err('bandRefineMax',Z[name+'_band']-Z[name+'_bandFine']);err('solarRefineMax',Z[name+'_solarMoment']-Z[name+'_swFine']);ck(np.array_equal(m.partial(float(t),float(r),'measured'),Z[name+'_direct']),'actual direct support');ck(c['PlanckDirectFraction']<.18,'direct coverage incomplete');ck(c['lowMissingFractionUpper']<3e-15,'low tail upper bound')
 # Independent Q125 column repeat, matched source, no new mass.
 new,_=m.column_flux(c['Ts'],T,q,N,c['S'],c['mu'],c['alb']);ck(np.array_equal(new,Z[name+'_new']),'column repeat')
for c in J['Q143']:
 a=np.load(D/'Q-143/states.npz')[c['case']+'_hist'][-1];ck(c['r']==a[6]*1e6 and c['N']==a[10] and c['I']==a[8],'actual Q143 number/r');ck(c['dragDomain']==(c['r']<=35),'drag separate strict radius');ck(abs(c['tauSW']-c['SW'][0]*c['N']*math.pi*(c['r']*1e-6)**2)<1e-12,'actual tau area')
ck(np.array_equal(Z['dryOld'],Z['dryNew']),'dry parity exact')
for src,T,r,w in [('compiled',159.99,9.7,10),('compiled',270.01,9.7,10),('compiled',200,100.01,10),('compiled',200,9.7,0.0442),('measured',200,9.7,2.4999),('measured',211,9.7,10),('measured',200,9.7,12.47)]:
 try:m.optical(T,r,[w],src)
 except ValueError:ck(True,'strict no clamp rejection')
 else:raise AssertionError('unsupported accepted')
try:m.properties(205.514,9.768,'measured')
except ValueError:ck(True,'strict direct broadband fail closed')
else:raise AssertionError('direct gap bypass')
(P/'verification.json').write_text(json.dumps(dict(status='PASS',checks=int(checks),maxResidual=worst),indent=2)+'\n');print(checks,worst)
