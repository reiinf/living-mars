"""Independent actual local phase stock, same-origin nuclei and event/lifetime verification."""
import provider as V
import phase_event as E
from scipy.integrate import quad
import numpy as np,json,hashlib,math
P=V.P;D=V.D;K=V.K;m,z,*_=K.C.q101.inputs();source=D/'Q-180/hybrid-state-05.npz';src=np.load(source);checks=0;maxerr={};replay={}
def eq(a,b,label,atol=0.,rtol=0.):
 global checks
 a,b=np.asarray(a),np.asarray(b);assert a.shape==b.shape;d=float(np.max(abs(a-b),initial=0));scale=max(1.,float(np.max(abs(b),initial=0)));assert d<=atol+rtol*scale,(label,d);checks+=max(1,a.size);maxerr[label]=max(d,maxerr.get(label,0.));return d
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
w,_=K.weights(.1,3)
for stem,solver in (('local-rk45','RK45'),('local','LSODA')):
 r=json.load(open(P/(stem+'.json')));a=np.load(P/(stem+'.npz'));assert r['sourceSHA']==sha(source) and r['archiveSHA']==sha(P/(stem+'.npz'))
 for case in r['cases']:
  c,mode,dt=case['cell'],case['mode'],case['subdt'];key=f'{c}_{mode}_{dt}';args=[a[f'{c}_opening_{k}']for k in ('q','I','N','U')]
  for k,x in zip(('q','I','N','U'),args):eq(x,src[k][c:c+1],'actual opening identity')
  q,I,N,U=[a[key+'_'+k]for k in ('q','I','N','U')];release=a[key+'_release'];born=a[key+'_born'];eq(q[:,:,:6],args[0][:,:,:6],'finite phase fixed W/H/dry/momentum');eq(q[:,:,5]-q[:,:,6],I.sum(axis=2),'explicit mantle representation',atol=2e-14)
  assert np.min(I)>=0 and np.min(N)>=0 and np.min(U)>=0
  o0=args[2].reshape(1,2,2,3).sum(axis=(1,3))+args[3].sum(axis=(1,3));o1=N.reshape(1,2,2,3).sum(axis=(1,3))+U.sum(axis=(1,3));eq(o0,o1,'local count by origin',atol=1e-8,rtol=2e-14)
  if mode!='old':
   ev=a[key+'_phaseEventTime'];assert np.array_equal(ev>=0,release>0);assert np.all((ev<0)|((I==0)&(N==0)&(ev<=200)))
   eq(a[key+'_phaseGrowGross']-a[key+'_phaseSublimGross'],I-args[1],'gross shared phase finite mass',atol=2e-14)
  if mode=='event' and dt==50:
   xx=E.phase(*args,z[c:c+1],200.,1.,w,False,subdt=50.,solver=solver);meta=xx[-1];xx=xx[:-1]
   for k,x in zip(('q','I','N','U','change','release','born'),xx):
    if k=='change':eq(x,I-args[1],'actual local replay '+k)
    else:eq(x,a[key+'_'+k],'actual local replay '+k)
   for k,x in meta.items():eq(x,a[key+'_'+k],'actual local replay '+k)
   replay[f'{stem}:{c}']=case['events']
r=np.load(P/'local-rk45.npz');s=np.load(P/'local.npz');overlap={}
for k in r.files:
 if '_event_' not in k or not k.endswith(('_q','_I','_N','_U')):continue
 a,b=r[k],s[k];d=float(abs(a-b).max());kind=k.split('_')[-1];x=overlap.setdefault(kind,dict(abs=0.,relative=0.));x['abs']=max(x['abs'],d);x['relative']=max(x['relative'],d/max(1e-300,float(abs(a).max())))
a=json.load(open(P/'event-audit.json'));assert a['maxError']<1e-5
(P/'verification-local.json').write_text(json.dumps(dict(checks=checks,replays=replay,maxAbsoluteErrors=maxerr,independentSolverOverlap=overlap,actualLifetimeCases=len(a['cases']),actualLifetimeMaxError=a['maxError']),indent=2,allow_nan=False)+'\n');print('PASS local',checks,overlap,flush=True)
