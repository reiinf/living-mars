"""Independent actual archive/optical-source audit, exact recurrence tests and guard parity."""
from pathlib import Path
import math,json,hashlib,statistics,dataclasses,sys,numpy as np
import run as r
e=r.e
P=e.P;D=e.D;O=e.O;C=e.C;Q=e.Q;K=e.K
count=0;worst={};rawNodes=0
def ck(v,k):
 global count
 assert v,k;count+=1
def err(a,b,tol,k):
 global count
 a,b=np.asarray(a),np.asarray(b);ck(a.shape==b.shape or b.ndim==0,k+' shape');v=float(np.max(abs(a-b),initial=0));worst[k]=max(worst.get(k,0.),v);ck(v<=tol,(k,v,tol));count+=a.size
def exact(a,b,k):
 global count
 ck(e.bits(a,b),k);count+=np.asarray(a).size
def get(meta):
 path=P/meta['file'];ck(path.stat().st_size==meta['size']<800000 and e.sha(path)==meta['sha256'],'archive file identity')
 with np.load(path,allow_pickle=False)as f:
  ck(set(f.files)==set(meta['arrays']),'archive field count');a={}
  for k,v in meta['arrays'].items():
   x=f[k];ck(list(x.shape)==v['shape'] and hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()==v['sha256'],'archive array identity');a[k]=x
 return a
R=json.loads((P/'results.json').read_text())
for f,h in R['sources'].items():ck(e.sha(D/f)==h,'actual original source SHA')
for k,h in R['cache'].items():ck(e.sha(O.CACHE/k)==h,'official cache exact hash')
# Independent direct Q144 original column heat and Q125 physical adding books.
# We compare full stage hashes and all saved output arrays, then separately
# verify flux signs/closure with plain arithmetic from the archived optical moments.
for case in [*R['case'].values(),*R['holdout'].values()]:
 cap=get(case['archive']);ck(e.sha(D/case['source'])==case['sourceSHA'],'original actual archive')
 rec,m,z=r.capture(case['source'])
 for k,v in rec.items():exact(v,cap[k],'independent pre-radiation actual input')
 b=r.heat(rec,m,z,'base');x=r.heat(rec,m,z,'batch');y=r.heat(rec,m,z,'reuse');r.compare(b,x);r.compare(b,y)
 ck(r.digest(b)==case['fieldSHA']==r.digest(y),'all fields exact baseline and candidates')
 for k,v in r.flat(b).items():exact(v,cap['result_'+k],'saved full radiation state and ledger')
 I=cap['q'][:,:,5]-cap['q'][:,:,6]-cap['q'][:,:,7];I=np.maximum(I,0);N=cap['N'][:,:,2];idx=np.argwhere(I>0);exact(idx,cap['active'],'active layers');ck(len(idx)==case['activeLayers'] and np.count_nonzero(I.sum(1)>0)==case['cloudCells'],'actual cloudy count')
 # Derive original radius independently from geometric ice mass and actual N.
 radius=np.zeros_like(I)
 radius[I>0]=(O.CORE**3+3*I[I>0]*1e18/(4*math.pi*O.RHO*N[I>0]))**(1/3)
 err(radius,cap['R'],2e-13,'independent finite radius')
 # Derive optical depth from saved additive moments, not from copied stage tau.
 sw=cap['moments'][:,0,:];E,S,G=np.moveaxis(cap['moments'],-1,0);ck(np.min(E)>0 and np.min(S)>=0 and np.all(S<=E+1e-14) and np.all(abs(G)<=S+1e-14),'passive spectral moments')
 ar=N[I>0]*math.pi*(radius[I>0]*1e-6)**2;tau=E[:,0]*ar;err(tau,cap['result_optTau'][I>0],2e-12,'finite cloud optical depth')
 dt=float(cap['record'][0]);A=cap['result_optActual'];active=I.sum(1)>0
 err(A[active,:4].sum(1)/dt,np.zeros(active.sum()),1e-9,'independent native LW closure W m-2')
 err(A[active,4:].sum(1)/dt,cap['S'][active],1e-8,'independent native SW closure W m-2')
 err((cap['result_layerHeat'].sum(1)+cap['result_surfaceHeat']+cap['result_deepHeat']-cap['result_ASR']+cap['result_OLR'])/dt,np.zeros(320),1e-8,'full coupled TOA W m-2')
 exact(cap['result_q'][:,:,:4],cap['q'][:,:,:4],'radiation no air mass/momentum');exact(cap['result_q'][:,:,5:],cap['q'][:,:,5:],'radiation no phase/species changes');exact(cap['result_s'][:,0],cap['s'][:,0],'radiation no ground water')
 if case['source'].startswith('Q-150/'):
  with np.load(D/case['source'],allow_pickle=False)as old:
   for k,v in case['sourceReplayResidual'].items():
    cur=cap['result_led_'+k[4:]] if k.startswith('rad_')else cap['result_'+k];err(cur,old[k],1e-8,'actual prior full radiative ledger')
 # Independent heldout direct raw moments per active row and exact batch,
 # not just flux parity or sampled center.
 for (i,j),v in zip(idx,cap['moments']):
  T=float(cap['T'][i,j]);rad=float(cap['R'][i,j]);a=np.vstack(e.BASE_RAW(T,rad));bb=np.vstack(e.candidate_raw(T,rad));exact(a,v,'actual native moments');exact(a,bb,'actual exact reused moments')
 # If 320 mostly clear, verify no cloudy correction on actual clear rows.
 err(cap['result_optActual'][~active],np.zeros((sum(~active),8)),0.,'no arbitrary clear cloud flux');err(cap['result_optTau'][~active],np.zeros((sum(~active),2)),0.,'no artificial clear cloud depth')
 print('verified',case['source'],flush=True)
# Standalone optical >35um actual source coordinates from Q143. No drag claim.
a=get(R['standaloneArchive']);wide=0
for name,row in R['standalone'].items():
 ck(e.sha(D/row['source'])==row['sourceSHA'],'prior radius source identity')
 with np.load(D/row['source'],allow_pickle=False)as f:
  v=f[name+'_hist'][-1];T,rad,I,N=map(float,v[[2,6,8,10]]);rad*=1e6
  ck((T,rad,I,N)==(row['T'],row['r'],row['I'],row['N']),'actual untouched T/r finite particle archive')
 b=e.BASE_RAW(T,rad);c=e.candidate_raw(T,rad);exact(np.vstack(b),a[name],'wide direct optical moment');exact(np.vstack(b),np.vstack(c),'wide exact batch')
 if rad>35:wide+=1;ck(not row['dragDomain'],'standalone not coupled')
 # Raw native recurrence across EVERY actual quadrature wavelength, beyond
 # moment averaging and include large x. Same exact input and output order.
 sw,_=e.solar_grid(rad,1);bl=e.fixed(1);lam=np.concatenate([sw,*[x[0]for x in bl]])
 n,k=O.ri(T,lam);x=2*math.pi*rad/lam;raw=e.mie_raw(x,n,k,False);fast=e.mie_raw(x,n,k,True);exact(raw,fast,'raw native Mie E/A/g at archived node');rawNodes+=len(x)
 # Additional independent quadrature refine=2 at observed large and small radii.
 if name in ('case0_dynamic','case5_dynamic','case6_dynamic','case7_dynamic'):
  aa=e.BASE_RAW(T,rad,refine=2);bb=e.candidate_raw(T,rad,refine=2);exact(np.vstack(aa),np.vstack(bb),'finer quadrature exact')
ck(wide>=2,'actual optical-only larger than drag guard')
# Invalid support requests must reject. Unsupported refine uses exact original.
for T,rad,source in [(159.,10.,'compiled'),(271.,10.,'compiled'),(205.,.799,'compiled'),(205.,100.1,'compiled'),(math.nan,4.,'compiled'),(205.,math.nan,'compiled'),(180.,4.,'measured'),(200.,4.,'invalid')]:
 messages=[]
 for f in (e.BASE_RAW,e.candidate_raw):
  try:f(T,rad,source)
  except (ValueError,ArithmeticError,OverflowError)as ex:messages.append((type(ex).__name__,str(ex)))
  else:raise AssertionError('unsupported source/radius/T accepted')
 ck(len(messages)==2,'both guard reject')
# Invalid broadband source requests exact behavior; refine>2 falls back.
a=e.BASE_RAW(205.3,1.,refine=3);b=e.candidate_raw(205.3,1.,refine=3);exact(np.vstack(a),np.vstack(b),'unvalidated quadrature mode exact fallback')
# Active N artificially reduced solely to test inherited coupled >35 refusal.
case=next(iter(R['case'].values()));cap=get(case['archive']);i,j=cap['active'][0]
n=cap['N'][i,:,2].copy();n[j]*=1e-10
for mode in ('base','batch','reuse'):
 with e.scoped(mode):
  try:O.column_flux(float(cap['Ts'][i]),cap['T'][i],cap['q'][i],n,float(cap['S'][i]),float(cap['mu'][i]),float(cap['alb'][i]))
  except ValueError as ex:ck('coupled radius guard >35um'in str(ex),'same coupled drag refusal')
  else:raise AssertionError('oversize dragged particle accepted')
ck(O.properties is e.BASE and Q.geometry is K.K.base_geometry,'scope restored')
# Timing summary independently derived and archive size limits.
B=R['benchmark']
for k,rows in B['stageTimings'].items():
 ck(len(rows)==3 and min(v['cpu']for v in rows)>0 and min(v['wall']for v in rows)>0,'paired CPU repetitions')
 for f in ('cpu','wall'):err(statistics.median(v[f]for v in rows),B['stageMedian'][k][f],1e-15,'stage median')
for k,rows in B['propertyTimings'].items():
 ck(len(rows)==3,'properties repeats');err(statistics.median(v['cpu']for v in rows),B['propertyMedianCPU'][k],1e-15,'property median')
for k in ('batch','reuse'):
 err(B['stageMedian'][k]['cpu']/B['stageMedian']['base']['cpu'],B['stageRatio'][k],1e-15,'stage ratio');err(B['propertyMedianCPU'][k]/B['propertyMedianCPU']['base'],B['propertyRatio'][k],1e-15,'optical ratio')
out=dict(checks=count,maxResiduals=worst,rawMieWavelengthNodes=rawNodes,actualStages=len(R['case'])+len(R['holdout']),standalone=len(R['standalone']),above35Standalone=wide,scope='Exact compiled-source replay on actual archived state and native recurrence; no direct measured broadband claim or interpolation')
(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(count,worst,rawNodes)
