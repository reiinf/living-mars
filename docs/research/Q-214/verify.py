"""Independent face/stock/quadrature/clock audit, including archive counterfactuals."""
from experiment import *
from scipy.integrate import quad
checks=0
def check(ok,msg):
 global checks;checks+=1
 if not ok: raise AssertionError(msg)

def ih(T):
 def cp(u):
  t=u/1000.;return 140.8749+47.15201*t-12.22770*t*t+1.721771*t**3-3.147210/t**2
 return float(T) if T<=310. else 310.+quad(lambda u:cp(u)/cp(310.),310.,T,epsabs=1e-11)[0]
def hs(a):return np.array([ih(v)for v in np.asarray(a).ravel()]).reshape(np.shape(a))
def close(a,b,abs=1e-8,rel=0.):return np.allclose(a,b,atol=abs,rtol=rel)
def stocks(state,x):
 Q,S,TD,y,T=state;E=q182.book(Q,S,y,x)
 return E,np.array([float(E[2]),float(S[:,2].sum()),float(S[:,1].sum()),float(y[2]),float(E[2]-S[:,2].sum()-S[:,1].sum()-y[2])])

def diagnostic(state,x,src):
 Q,S,TD,y,T=state;d=decode(state,x);potSurface=q182.CS*g.Tm+float(S[0,0])*g.hs(g.Tm,'ice',p)-float(S[0,1]);potPore=q182.at(q182.TM,*y[:2],x['V'],0.)[0]-y[2]
 return dict(surfaceK=float(d[0]),deepK=float(np.max(TD)),poreK=float(d[3]),surfaceLiquid=float(d[2]),poreLiquid=float(d[6]),surfaceWater=float(d[14]),atmosphericWater=float(d[13]),poreWater=float(y[1]),pressurePa=float(d[10]),surfaceMeltThresholdDeficitJm2=float(max(0.,potSurface)),poreMeltThresholdDeficitJm2=float(max(0.,potPore)),sourceRemainingJm2=float((T-src['Tref'])@src['cap'])if len(T)else 0.)

def refs():
 deep,none,records,micros,scopes,hashes=chain();x,opening0,src=opening(4)
 out={};replay=0
 for label,seq in [('reference',deep),('none',none)]:
  z0=[seq[0][k]for k in KEYS];prev=z0;ss=src.copy()
  if label=='none':ss['cap']=np.zeros(0);ss['n']=0;ss['connect']=0.;ss['internal']=0.
  E0,c0=stocks(z0,x);cumTOA=np.longdouble(0.);cumSource=np.longdouble(0.);cumSurface=np.longdouble(0.);data=[];rows=[];j0=0
  for (qn,*_),a,ref in zip(SCOPES,seq,deep):
   N=len(ref['records']);check(all(np.array_equal(a[k],prev[i])for i,k in enumerate(KEYS)),('archived continuity',label,qn));check(np.array_equal(a['records'][:N],records[j0:j0+N]),('clock',label,qn));
   for j in range(N):
    n=[a['steps_'+k][j]for k in KEYS];dt=float(a['records'][j][0]);toa=float(a['history'][j][1 if qn==188 else 2]);F=float(a['history'][j][2 if qn==188 else 3]);cumTOA+=np.longdouble(toa);cumSource+=np.longdouble(F)
    E,c=stocks(n,x);dryDelta=float(n[1][:,2].sum()-prev[1][:,2].sum());cumSurface+=np.longdouble(F-dryDelta)
    delta=c-c0;err=delta[0]-cumTOA-cumSource;check(abs(err)<1e-5,('exact archive energy',label,qn,j,err))
    di=diagnostic(n,x,ss);di.update(dict(elapsedSeconds=float(a['records'][j][1]+dt/2-x['tstart']),sourceDeliveredJm2=float(cumSource),TOAJm2=float(cumTOA),dryToSurfaceJm2=float(cumSurface),delta=delta.tolist(),residualJm2=float(err)));rows.append(di)
    check(di['deepK']<=350. and min(n[2].ravel())>=g.Tlo,('reference cap',label,qn,j))
    if len(n[-1]):check(abs(di['sourceRemainingJm2']+cumSource-(z0[-1]-ss['Tref'])@ss['cap'])<4e-6,('reference source conservation',qn,j))
    if j in {0,N-1}:
     got=step(prev,ss,x,a['records'][j],micros[j0+j]);
     for k,u,v in zip(KEYS,got[:5],n):check(np.array_equal(u,v),('exact prior operator selected',label,qn,j,k));replay+=1
    prev=n
   j0+=N
  out[label]=dict(rows=rows,initial=diagnostic(z0,x,ss),n=len(rows),replayArrays=replay)
 return x,out

def audit(label,xref):
 r=json.loads((P/f'{label}.json').read_text());x,state,src=opening(r['index']);E0,c0=stocks(state,x);A=float(x['m'].area[0]);initial=diagnostic(state,x,src);source0=initial['sourceRemainingJm2'];refs0,none,records,micros,scopes,hashes=chain()
 check(hashes==r['referenceArchives'],('archive lineage',label));check(abs(source0*A-r['initialSourceJ'])<.01,('same initial J',label));check(src['sourceExcessJ']==r['source']['sourceExcessJ'],('same source metadata',label));check(np.allclose(src['cap'],r['source']['cap'],atol=0,rtol=0),('capacity',label))
 t=0.;source=np.longdouble(0.);toa=np.longdouble(0.);up=np.longdouble(0.);netPore=np.longdouble(0.);gains=0.;losses=0.;j=0;rows=[];replay=0;mxSource=0.;mxDry=0.;mxStock=0.;mxWater=0.;mxPore=0.;M0=float(state[0][:,:,5].sum()+state[1][:,0].sum()+state[3][1]);C=x['Cdeep'];lastCandidates=[]
 for f in r['files']:
  path=P/f['file'];check(sha(path)==f['sha'],('hash',label,path.name));check(path.stat().st_size<800000,('size',path.name))
  with np.load(path) as a:
   for z in range(f['n']):
    n=[a[k][z]for k in KEYS];Q,S,TD,Y,T=n;Q0,S0,TD0,Y0,T0=state;H=a['history'][z];F=a['F'][z];pre=a['preTD'][z];preS=a['preS'][z];flux=a['flux'][z];rec=a['record'][z];dt=float(rec[0]);k=src['index']
    check(np.array_equal(rec,records[j]) and a['micro'][z]==micros[j] and a['scope'][z]==scopes[j],('same forcing',label,j));check(abs(x['tstart']+t+dt/2-rec[1])<1e-8,('clock',label,j));t+=dt;check(H[0]==t,('elapsed',label,j))
    source+=np.longdouble(F[0]);toa+=np.longdouble(H[1]);check(F[0]==H[2],('source history',label,j));gains+=max(0.,F[0]);losses+=max(0.,-F[0]);
    # Closed source network: exact receiver layer, unaffected other layers,
    # independent Fourier flux from the accepted temperatures.
    delta=src['cap']*(T-T0);sourceErr=float(np.max(abs(delta-np.r_[F[1:]-F[:-1],-F[-1]])));mxSource=max(mxSource,sourceErr);check(sourceErr<3e-6,('source layer ledger',label,j))
    expect=dt*np.r_[src['connect'],np.full(src['n']-1,src['internal'])]*np.diff(np.r_[pre[0,k],T]);check(close(F,expect,3e-6),('contact conduction',label,j))
    change=C*(hs(pre)-hs(TD0));wanted=np.zeros_like(pre);wanted[0,k]=F[0];check(close(change,wanted,3e-6),('exact source receiving layer',label,j));check(np.array_equal(np.delete(pre,k,axis=1),np.delete(TD0,k,axis=1)),('unaffected nodes',label,j))
    check(np.min(np.r_[pre[0,k],T])>=min(T0.min(),TD0[0,k])-1e-9 and np.max(np.r_[pre[0,k],T])<=max(T0.max(),TD0[0,k])+1e-9,('passive source range',label,j))
    check(close(hs(pre)@C,preS[:,2],3e-6) and close(hs(TD)@C,S[:,2],3e-6),('dry enthalpy',label,j))
    de=C*(hs(TD)-hs(pre));err=float(np.max(abs(de-(flux-np.c_[flux[:,1:],np.zeros(1)]))));mxDry=max(mxDry,err);check(err<2e-5,('dry ledger',label,j,err));check(close(flux[:,1:],dt*x['K'][:,1:]*(TD[:,:-1]-TD[:,1:]),3e-6),('independent neighbor Fourier flux',label,j));up-=np.longdouble(flux[0,0]);netPore+=np.longdouble(a['poreHeat'][z]);pe=float(abs((Y[2]-Y0[2])-a['poreHeat'][z]));mxPore=max(mxPore,pe);check(pe<2e-6 and np.array_equal(Y[:2],Y0[:2]),('sealed pore heat/mass',label,j))
    di=diagnostic(n,x,src);check(di['deepK']<=350 and min(pre.ravel())>=g.Tlo and max(pre.ravel())<=350 and min(TD.ravel())>=g.Tlo,('dry domain',label,j));check(close(decode(n,x),H[6:26],1e-8),('decoded frame',label,j));check(di['pressurePa']>0,('positive pressure',label,j));
    mass=float(Q[:,:,5].sum()+S[:,0].sum()+Y[1]);mxWater=max(mxWater,abs(mass-M0));check(abs(mass-M0)<1e-10,('water',label,j));check(abs(di['sourceRemainingJm2']+source-source0)<4e-6,('finite stock',label,j))
    E,c=stocks(n,x);delta=c-c0;err=float(delta[0]-toa-source);mxStock=max(mxStock,abs(err));check(abs(err)<1e-5,('closed total energy vs TOA',label,j));full=E-E0;full[2]-=toa+source;check(np.max(abs(full)/np.maximum(1.,abs(E0)))<2e-10,('all D,W,E,J stocks',label,j));check(close(H[-4:],np.asarray(full,float),3e-6),('archived full residual',label,j))
    di.update(dict(elapsedSeconds=t,sourceDeliveredJm2=float(source),TOAJm2=float(toa),dryToSurfaceJm2=float(up),poreHeatJm2=float(netPore),delta=delta.tolist(),residualJm2=err));rows.append(di)
    if z in {0,f['n']-1}:
     got=step(state,src,x,rec,micros[j]);
     for key,u,v in zip(KEYS,got[:5],n):check(np.array_equal(u,v),('exact variant replay',label,j,key));replay+=1
    state=n;j+=1
 check(j==r['nSteps'] and t==r['acceptedSeconds'],('total accepted',label))
 if r['failure']:
  e=r['failure'];before=[a.copy() for a in state]
  try:step(state,src,x,np.array(e['trialRecord']),e['micro'])
  except (ValueError,RuntimeError,ArithmeticError) as err:check(str(err)==e['error'],('exact rejection',label))
  else:raise AssertionError(('failed to reject',label))
  check(all(np.array_equal(a,b)for a,b in zip(before,state)),('atomic rejection',label))
 check(abs(rows[-1]['sourceRemainingJm2']*A-r['finalSourceJ'])<.01 and abs(float(source)*A-r['netDeliveryJ'])<.01,('finite final',label))
 return dict(rows=rows,initial=initial,n=j,replayArrays=replay,depthCenterM=src['depthCenter'],grossOutJm2=gains,grossReturnJm2=losses,failure=r['failure'],maxSourceFaceErr=mxSource,maxDryFaceErr=mxDry,maxColumnErr=mxStock,maxWaterErr=mxWater,maxPoreHeatErr=mxPore)

def summarize(data):
 # Causal estimate with common opening and clock. Difference from no source
 # includes radiative feedback, not claimed causal tracer of individual J.
 nn=data['none']['rows'];out={}
 for label,s in data.items():
  a=s['rows'];step=[];peak={k:max(a,key=lambda r:r[k])for k in ('surfaceK','deepK','poreK','surfaceLiquid','poreLiquid')};minDef={k:min(a,key=lambda r:r[k])for k in ('surfaceMeltThresholdDeficitJm2','poreMeltThresholdDeficitJm2')}
  for z,(u,v)in enumerate(zip(a,nn)):
   check(u['elapsedSeconds']==v['elapsedSeconds'],('common comparison clock',label,z));diff=np.array(u['delta'])-np.array(v['delta']);toa=u['TOAJm2']-v['TOAJm2'];src=u['sourceDeliveredJm2'];res=float(diff[0]-toa-src);check(abs(res)<1e-5,('matched closed budget',label,z,res))
   # Source delivered into dry substrate = extra retained dry energy + extra dry→surface conduction.
   path=u['dryToSurfaceJm2']-v['dryToSurfaceJm2'];check(abs(src-diff[1]-path)<1e-5,('path energy',label,z))
   item=dict(**u,elapsedSols=u['elapsedSeconds']/SOL,extraTOAJm2=toa,extraComponentsJm2=diff.tolist(),extraDryToSurfaceJm2=path,extraSurfaceK=u['surfaceK']-v['surfaceK'],extraPoreK=u['poreK']-v['poreK'],extraAirWaterKgM2=u['atmosphericWater']-v['atmosphericWater'],matchedResidualJm2=res)
   if z==0 or u['elapsedSeconds']//SOL!=a[z-1]['elapsedSeconds']//SOL or z==len(a)-1:step.append(item)
   if z==len(a)-1:last=item
  scope={k:v for k,v in s.items()if k!='rows'};scope.update(dict(peak=peak,minThresholdDeficit=minDef,final=last,matchedSampled=step,maxSurfaceDeltaVsNone=max(u['surfaceK']-v['surfaceK']for u,v in zip(a,nn)),maxPoreDeltaVsNone=max(u['poreK']-v['poreK']for u,v in zip(a,nn)),peakExtraAirWater=max(u['atmosphericWater']-v['atmosphericWater']for u,v in zip(a,nn))))
  if last['sourceDeliveredJm2']>0:scope['deliveryShares']=dict(extraNetTOALoss=-last['extraTOAJm2']/last['sourceDeliveredJm2'],dryStorage=last['extraComponentsJm2'][1]/last['sourceDeliveredJm2'],toSurface=last['extraDryToSurfaceJm2']/last['sourceDeliveredJm2'],netColumn=last['extraComponentsJm2'][0]/last['sourceDeliveredJm2'])
  out[label]=scope
 return out
if __name__=='__main__':
 x,data=refs();print('reference checks',checks,flush=True)
 for l in ('shallow','middle'):
  data[l]=audit(l,x);print('audited',l,checks,flush=True)
 out=summarize(data);result=dict(checks=checks,cases=out,experimentSHA=sha(P/'experiment.py'),verifySHA=sha(P/'verify.py'))
 (P/'verification.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
 print(json.dumps({k:{'n':v['n'],'peak':{i:j[i] for i,j in v['peak'].items()},'final':v['final'],'deliveryShares':v.get('deliveryShares'),'failure':v.get('failure')}for k,v in out.items()},indent=2),flush=True)
