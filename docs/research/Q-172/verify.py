"""Independent table node/calibration, actual query and complete stage audit.
Empirical local error envelopes not a proof over unsampled rectangles.
"""
from pathlib import Path
import numpy as np,json,hashlib,math,sys,statistics
# Import own experiment before it places prior repo paths first.
import experiment as e
t=e.tab;P=e.P;D=e.D;K=e.K;X=e.X;E=e.E
count=0;worst={};replay={}
def ck(b,k):
 global count
 assert b,k;count+=1
def err(x,y,tol,k):
 global count
 x,y=np.asarray(x),np.asarray(y);ck(x.shape==y.shape or y.ndim==0,k+' shape');d=float(np.max(abs(x-y),initial=0));worst[k]=max(worst.get(k,0.),d);ck(d<=tol,(k,d,tol));count+=x.size
def eq(x,y,k):
 global count
 ck(e.bits(x,y),k);count+=np.asarray(x).size
def read(meta):
 p=P/meta['file'];ck(p.stat().st_size==meta['bytes']<800000 and t.sha(p)==meta['sha256'],'archive file hash')
 with np.load(p,allow_pickle=False)as f:
  ck(set(f.files)==set(meta['arrays']),'archive field set');out={}
  for k,v in meta['arrays'].items():
   x=f[k];ck(list(x.shape)==v['shape'] and hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()==v['sha256'],'archive raw hash');out[k]=x
 return out
T=t.Table();meta=T.meta
for f,h in meta['sources'].items():ck(t.sha(D/f)==h,'pinned actual original source SHA')
for k,h in meta['cache'].items():ck(t.sha(t.O.CACHE/k)==h,'canonical local Q144 source cache')
ck(len(T.M)==len(T.coords)==meta['evals'] and T.M.shape[1:]==(37,3),'derived moment table shape')
ck(T.M.nbytes+T.coords.nbytes==meta['rawBytes'] and (P/'table.npz').stat().st_size==meta['tableBytes'],'table memory/file bytes')
for x in T.M:ck(t.passive(x) and float(x[:,0].max())<=t.UPPER,'passive node and finite-wave envelope')
# Confirm finite-series conservative upper using independent algebra and
# uniform refractive-index knot extrema (not infinite series/whole flux).
nmin=t.O.A[:,1:13].min();kmax=t.O.A[:,13:].max();d=2+nmin*nmin-kmax*kmax;ck(d>0,'finite Rayleigh denominator domain')
f=1+3/d;x=.001;ray=4*x*f+8/3*x**4*f*f;Nover=1+6*x**(-2/3)+11/x;Ebound=4*Nover*(Nover+2/x)
err(ray,meta['finiteBound']['rayleigh'],1e-14,'independent Rayleigh bound')
err(Ebound,meta['finiteBound']['partialWave'],1e-7,'independent finite wave bound')
ck(meta['finiteBound']['absoluteMomentDiffUpper']==2*meta['finiteBound']['extinctionUpper'] and meta['finiteBound']['budget']==t.BUDGET,'conservative optical-depth budget')
for c in meta['cells']:
 C=T.M[c['nodes']];tt,rr=t.getpoint(c,.5,.5);cal=c['calibration'];err([tt,rr],T.coords[cal['node']],1e-13,'calibration coordinate')
 mid=float(np.max(abs(t.interp(C,.5,.5)-T.M[cal['node']])));err(mid,cal['maxAbs'],1e-15,'calibration moment error');err(4*mid+1e-4,c['envelope'],1e-15,'empirical envelope defined by center only')
 accepted=True
 for v in c['validation']:
  tt,rr=t.getpoint(c,v['u'],v['v']);err([tt,rr],T.coords[v['node']],1e-13,'independent table challenge coordinate')
  x=float(np.max(abs(t.interp(C,v['u'],v['v'])-T.M[v['node']])));err(x,v['maxAbs'],1e-15,'challenge moment error');ck((x<=c['envelope'])==v['passEnvelope'],'challenge flag');accepted=accepted and x<=c['envelope']
 ck(accepted==c['empiricalAccepted'],'challenge gate')
 # No cross-boundary interpolation between unchanged Q144 and extended Q167.
 r0,r1=c['bounds'][2:];ck(r1<=100 if c['branch']=='legacy'else 100<r0<=r1<=250,'separate numerical branches')
ck(meta['split']==len(meta['splitParents'])==4,'deterministic adaptive splits')
for T0,r0,reason in ((190.,105.,'outside'),(190.,200.,'outside'),(180.,40.,'outside'),(235.,90.,'outside')):
 v,why,b,_=T.lookup(T0,r0,1e-12,t.BUDGET);ck(v is None and why==reason and b==0.,'no table extrapolate, exact fallback')
for T0,r0 in ((159.,1.),(271.,2.),(200.,.79),(200.,250.1),(math.nan,4.)):
 try:T.lookup(T0,r0,1e-12,t.BUDGET)
 except ValueError:ck(True,'invalid source domain guard')
 else:raise AssertionError('outside source domain accepted')
# Original Q144 exact overlap and Q167 independent sampled derived node.
for i in (0,10,len(T.M)-1):
 tt,rr=map(float,T.coords[i]);v=t.direct(tt,rr);eq(v,T.M[i],'independent exact source node replay')
# Actual archive comparisons and optical-only per-query budget.
R=json.loads((P/'stage-results.json').read_text())
ck(R['status']=='complete' and R['tableSHA']==t.sha(P/'table.npz'),'complete actual stage package')
def book(q,s,z,m):
 B=np.stack(((q[:,:,0]-q[:,:,5]).sum(1),q[:,:,5].sum(1)+s[:,0],q[:,:,4].sum(1)+s[:,1]+s[:,2]+K.p.g*z*(q[:,:,0].sum(1)+s[:,0]),m.radius*np.cross(m.xyz[:,None,:],q[:,:,1:4])[:,:,2].sum(1)+K.C.OMEGA*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)*(q[:,:,0].sum(1)+s[:,0])+s[:,3]),axis=1)
 return m.area.astype(np.longdouble)@B.astype(np.longdouble)
def query_audit(c):
 Q=read(c['queryArchive']['archive']);coords=Q['coords'];direct=Q['ref'];app=Q['approx'];cells=Q['cell'];kinds=c['queryArchive']['kinds'];counts={};maxer=0;maxnorm=0
 for z,ref,v,cell in zip(coords,direct,app,cells):
  T0,r,area,j,k,kid,cost=z;kind=kinds[int(kid)];counts[kind]=counts.get(kind,0)+1;ck(t.passive(ref)and t.passive(v),'actual queried passive moments')
  ee=float(np.max(abs(ref-v))*area);maxer=max(maxer,ee)
  if kind.startswith('exact'):
   eq(ref,v,'exact fallback reference');ck(cost==0,'no approximate budget charged on exact fallback')
  else:
   got,why,cst,rc=T.lookup(float(T0),float(r),float(area),float(cost)+1e-18,'hybrid')
   # finite-only acceptance is also identical in hybrid lookup for that coordinate.
   ck(why==kind and rc is not None and got is not None,'actual accepted table entry rederived')
   eq(got,v,'actual table interpolated moment');err(cst,cost,1e-18,'actual scaled envelope')
   err(np.asarray(rc['bounds']),cell,0.,'actual cell identity')
   ck(ee<=cost+1e-18,'actual independent holdout within declared envelope');maxnorm=max(maxnorm,ee/max(cost,1e-300))
 ck(counts==c['kinds'],'actual query acceptance counts');err(maxer,c['maxWeightedMomentError'],1e-18,'actual measured optical τ max')
 return Q,maxnorm
for name,row in R['cases'].items():
 A,m,z,kw,oldmeta=e.load(row['source'].split('/')[-1]);ck(t.sha(D/row['source'])==row['sourceSHA'],'actual Q162 archive source hash')
 native=read(row['exactOutputArchive'])
 for k,v in native.items():
  if k in A:eq(np.asarray(v,dtype='<f8'),A[k],'exact stage prior stored field')
  else:
   q=oldmeta['omitted'][k];ck(hashlib.sha256(np.asarray(v,dtype='<f8').tobytes()).hexdigest()==q['sha256'],'exact stage prior omitted hash')
 # Independently recompute water and nuclei stocks, without dropping cohorts.
 B0=book(A['q0'],A['s0'],z,m);Aarea=m.area.astype(np.longdouble);N0=Aarea@(A['N0'].sum((1,2))+A['U0'].sum((1,2,3))+A['Ng0'].sum(1)).astype(np.longdouble)
 for mode,c in row['comparisons'].items():
  queries,maxnorm=query_audit(c);app=read(c['outputArchive']);ck(not c['violations'],'no table envelope violations in actual heldout')
  for k,v in app.items():
   diff=float(np.max(abs(v-native[k]),initial=0));err(diff,c['fields'][k]['abs'],1e-15,'actual stage saved field error')
  b=book(app['q'],app['s'],z,m)-B0;toa=Aarea@(app['ASR']-app['OLR']).astype(np.longdouble);err(np.asarray([b[0]/B0[0],b[1]/B0[1],(b[2]-toa)/B0[2]]),0.,2e-10,'independent dry/water/energy global balance')
  N1=Aarea@(app['N'].sum((1,2))+app['U'].sum((1,2,3))+app['Ng'].sum(1)).astype(np.longdouble);err((N1-N0)/max(1.,abs(N0)),0.,2e-10,'independent total finite cohorts')
  q8=app['q'];I=app['I'];N=app['N'];ck(np.min(I)>=0 and np.min(N)>=0 and np.all(N[I>0]>0),'no dropping or invalid positive cohorts');err(q8[:,:,5]-q8[:,:,6]-q8[:,:,7],I.sum(2),np.max(128*np.finfo(float).eps*np.maximum(q8[:,:,5],1e-30)),'whole q8/cohort representation')
  dt=float(A['record'][0]);err((app['layerHeat'].sum(1)+app['surfaceHeat']+app['deepHeat']-app['ASR']+app['OLR'])/dt,0.,1e-8,'independent full radiation TOA')
  replay[name+'-'+mode]=dict(maxActualEnvelopeUtilization=maxnorm,goActual=c['goActual'])
  ck(c['goActual']==(not c['violations'] and c['maxColumnFluxWm2']<=.01 and c['fields']['q']['abs']<=2. and c['fields']['s']['abs']<=2. and c['fields']['N']['relativeToMax']<=1e-5),'predeclared observed acceptance')
 if 'medians'in row:
  selected=row['selected'];bb=row['exactTiming'];cc=row['comparisons'][selected]['timing'];ck(len(bb)==len(cc)==3,'three matched real CPU/wall')
  for key,rows in [('exact',bb),(selected,cc)]:
   for f in ('cpu','wall','rssPeak'):err(statistics.median(v[f]for v in rows),row['medians'][key][f],1e-12,'timing medians')
  for f in ('cpu','wall'):err(row['medians'][selected][f]/row['medians']['exact'][f],row['selectedRatio'][f],1e-15,'actual ratio')
 print('audited',name,flush=True)
# Independent complete late step re-run, compare every original and approximate
# ledger (including fields retained only as numerical diffs), plus direct τ checks.
if '--replay'in sys.argv:
 name='cohortfastresume-last';r=R['cases'][name];A,m,z,kw,oldmeta=e.load(name+'.npz');base,B,_=e.run(A,m,z,kw,T,'exact');e.prior(A,oldmeta,base)
 for mode in ('finite','hybrid'):
  app,V,_=e.run(A,m,z,kw,T,mode);co=e.compare(base,app,B,V,float(A['record'][0]));old=r['comparisons'][mode]
  for k,v in co['fields'].items():err(v['abs'],old['fields'][k]['abs'],1e-15,'independent complete ledger error')
  ck(co['kinds']==old['kinds'] and not co['violations'],'same actual query budget and envelope')
  err(co['maxColumnFluxWm2'],old['maxColumnFluxWm2'],1e-15,'actual optical source error')
 print('replay passed',flush=True)
# Q167 archived genuine/trace optical-only: all exact fallback/reference moments
# unchanged, no altered Q155 support, actual per-bin envelope observed.
ext=json.loads((P/'extended-results.json').read_text());ck(t.sha(D/'Q-167/cohorts.npz')==ext['sourceSHA'],'actual Q167 derived archive hash')
with np.load(D/'Q-167/cohorts.npz',allow_pickle=False)as f:
 for c in ext['cases']:
  name=c['name'];ck(t.sha(D/'Q-161'/c['source'])==c['sourceSHA'],'actual Q161 source hash')
  orig=f[name+'_full'];mom=f[name+'_mom'];r=f[name+'_r'];N=f[name+'_N'];T0=f[name+'_T'];new=orig.copy();remaining=t.BUDGET;active=set(v['j']for v in c['queries'])
  for j in active:new[j]=0
  for v in c['queries']:
   j,k=v['j'],v['k'];rr=float(r[j,k]);tt=float(T0[j]);area=float(N[j,k]*math.pi*(rr*1e-6)**2)
   a,kind,cost,_=T.lookup(tt,rr,area,remaining)
   if a is None:v0=mom[j,k];kind='exact-'+kind
   else:v0=a*N[j,k]*math.pi*(rr*1e-6)**2;remaining-=cost
   ck(kind==v['kind'],'actual extended fallback/table classification');err(cost,v['cost'],1e-18,'actual extended budget');d=float(np.max(abs(v0-mom[j,k])));err(d,v['error'],1e-18,'actual extended bin error');ck(d<=cost+1e-20,'actual extended measured envelope')
   new[j]+=v0
  err(np.max(abs(new-orig)),c['maxOpticalMomentError'],1e-15,'actual extended total τ error')
  ck(not c['violations'],'actual Q167 no envelope violation')
  ck(max(map(abs,c['fluxError']))==c['maxFluxErrorWm2'],'actual extended reported flux error')
ck(len(ext['cases'])==12,'all actual Q167 rejected endpoint columns')
ck(len(ext['trace']['times']['direct'])==len(ext['trace']['times']['table'])==3,'actual trace 3 paired CPU/wall')
for x in ext['trace']['times']['table']:ck(x['kind']=='finite-bound'and x['absTauError']<=x['cost'],'actual restored trace finite bound')
ck(all(x['exactArchivedBin'] for x in ext['trials']),'true extended exact outside-table fallback')
out=dict(checks=count,maxResiduals=worst,actualStages=replay,independentFullReplay='--replay'in sys.argv,scope='Actual native direct optical table challenge and heldout state. Empirical envelopes observed only; conservative finite-series τ bound conditional, not nonlinear flux or general time evolution.')
(P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(count,worst,replay)
