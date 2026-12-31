"""Independent actual data and direct special-function Mie; no producer execution."""
from model import *
from scipy.special import jv,hankel1
checks=0;counts={}
def ck(v,label):
 global checks
 if not np.all(v):raise AssertionError(label)
 checks+=np.size(v);counts[label]=counts.get(label,0)+np.size(v)
def direct(x,m):
 # Direct complex cylindrical Bessel functions, not downward logarithmic derivative.
 N=int(np.ceil(x+4*np.cbrt(x)+2));n=np.arange(1,N+1);j=np.arange(N+1)+.5
 psi=np.sqrt(np.pi*x/2)*jv(j,x);xi=np.sqrt(np.pi*x/2)*hankel1(j,x)
 z=m*x;ip=np.sqrt(np.pi*z/2)*jv(j,z);di=ip[:-1]-n/z*ip[1:];dp=psi[:-1]-n/x*psi[1:];dx=xi[:-1]-n/x*xi[1:]
 a=(m*ip[1:]*dp-psi[1:]*di)/(m*ip[1:]*dx-xi[1:]*di)
 b=(ip[1:]*dp-m*psi[1:]*di)/(ip[1:]*dx-m*xi[1:]*di)
 E=2*np.sum((2*n+1)*(a+b).real)/x**2;S=2*np.sum((2*n+1)*(abs(a)**2+abs(b)**2))/x**2
 G=4/x**2*(np.sum((2*n+1)/(n*(n+1))*np.real(a*np.conj(b)))+np.sum(n[:-1]*(n[:-1]+2)/(n[:-1]+1)*np.real(a[:-1]*np.conj(a[1:])+b[:-1]*np.conj(b[1:]))))
 return np.array([E,S,G])
R=json.load(open(P/'results.json'));A=np.load(P/'cohorts.npz');Q=load('q167_verify161',D/'Q-161/model.py')
ck(R['cacheHash']==O.sha(O.CACHE/'iy11.npz'),'cache');
q144=json.load(open(D/'Q-144/results.json'));ck(R['cacheHash']==q144['dataHashes']['iy11.npz'],'pinned Q144 cache')
for k,h in R['sourceHashes'].items():ck(O.sha(D/k)==h,'source hash')
maxdirect=0.;maxrec=0.;maxover=0.;maxquad=0.;maxbook=0.;maxsum=0.
for T,r in [(160.,250.),(197.8282873121084,130.46508930652208),(195.,245.99205219504685),(270.,250.),(180.,100.)]:
 for w in [.1,.3,.8,2.1,10.,35.,100.,200.]:
  n,k=O.ri(T,np.array([w]));x=2*np.pi*r/w;m=complex(n[0],k[0]);a=optical(T,r,[w])[0];b=optical(T,r,[w],fine=2)[0];maxrec=max(maxrec,float(np.max(abs(a-b))));ck(abs(a-b)<.001,'deeper recurrence convergence')
  # Avoid Bessel overflow at highly absorbing complex arguments; direct only where independently finite.
  if abs((m*x).imag)<400:
   c=direct(x,m);ck(np.isfinite(c),'direct finite');maxdirect=max(maxdirect,float(np.max(abs(a-c))));ck(abs(a-c)<(2e-6 if r>100 else .001),'direct Bessel agreement')
  if r<=100:
   c=O.optical(T,r,[w])[0];maxover=max(maxover,float(np.max(abs(a-c))));ck(np.array_equal(a,c),'Q144 exact overlap optical')
for T,r in [(180.,4.),(195.,100.)]:
 ck(np.array_equal(allmom(T,r),np.vstack((O.properties(T,r)[0],O.properties(T,r)[1],O.properties(T,r)[2]))),'Q144 exact band overlap')
for name,T,r in R['tests']:
 a=A[name+'_base'];b=A[name+'_fine'];maxquad=max(maxquad,float(np.max(abs(a-b))));ck(abs(a-b)<.01,'spectral quadrature/refined recurrence')
 for c in (a,b):ck(c[:,0]>=c[:,1],'E>=S');ck(c[:,1]>=abs(c[:,2]),'S>=|Sg|')
for e in R['cases']:
 key=e['key'];idx=e['index'];tag='0' if idx==0 else '1';a=np.load(D/'Q-161'/e['source']);name=key+'_'+tag;I=a[key+'_I'][idx];N=a[key+'_N'][idx];q=a[key+'_q'][idx];r=Q.radius(I,N)*1e6
 for v,w in [(I,A[name+'_I']),(N,A[name+'_N']),(q,A[name+'_q']),(r,A[name+'_r'])]:ck(v==w,'actual immutable state')
 ck(O.sha(D/'Q-161'/e['source'])==e['sourceHash'],'actual source file')
 m=A[name+'_mom'];full=A[name+'_full'];large=A[name+'_large'];bad=np.array(e['bad'])
 ck(np.array_equal(full[~bad],a[key+'_op'+tag][~bad]),'accepted layer unchanged')
 ck(abs(full[bad]-m.sum(axis=1)[bad])<1e-12,'all cohort sum')
 ck(abs(large-m.__mul__((r>100)[:,:,None,None]).sum(axis=1))<1e-12,'large tail sum')
 ck(np.all(m[I==0]==0),'zero mass moments')
 ck(np.all(m[(I>0)&bad[:,None]][:,:,0]>0),'all positive rejected-layer cohorts retained')
 ck(full[:,:,0]>=full[:,:,1],'passive E>=S');ck(full[:,:,1]>=abs(full[:,:,2]),'passive S>=|Sg|')
 f=A[name+'_flux'];res=max(abs(f[:4].sum()),abs(f[4:].sum()-e['S']));maxbook=max(maxbook,res);ck(res<1e-8,'matched radiation ledger')
 for j in np.flatnonzero(bad):
  # Recompute one actual largest cohort per formerly rejected layer independently from archived radius/N.
  k=np.argmax(np.where(I[j]>0,r[j],0));coef=N[j,k]*np.pi*(r[j,k]*1e-6)**2;new=allmom(float(e['T'][j]),float(r[j,k]))*coef
  d=np.max(abs(new-m[j,k]));maxsum=max(maxsum,float(d));ck(d<1e-12,'largest actual cohort reproduction')
 # Original strict Q155 failure still present if rejected source; no new accepted transport.
 if key.endswith('_2') and key.startswith('q126'):ck(bool(e['dragGuard']),'unchanged drag NO-GO')
trace=R['trace'];area=trace['area'];ck(abs(area-trace['activeNPerM2']*np.pi*trace['radiusM']**2)<1e-32,'trace finite number area');ck(abs((4*np.pi/3*917*trace['activeNPerM2']*((trace['radiusM'])**3-(.8e-6)**3))-trace['iceKgM2'])<1e-32,'trace finite ice')
for T,r,w in [(159.,200.,1),(271.,200.,1),(190.,251.,1),(190.,250.,.05),(190.,130.,3e6),(190.,.79,1)]:
 try:optical(T,r,[w])
 except ValueError:ck(True,'strict domain rejection')
 else:raise AssertionError('guard')
out=dict(checks=int(checks),categories=counts,maxDirect=maxdirect,maxRecurrence=maxrec,maxOverlap=maxover,maxSpectral=maxquad,maxLedger=maxbook,maxCohort=maxsum,status='PASS')
(P/'verification.json').write_text(json.dumps(out,indent=2));print(out)
