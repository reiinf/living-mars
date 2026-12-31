"""Independent actual archive replay, cache mutation/guard checks and finite sphere budget."""
from pathlib import Path
import hashlib,json,dataclasses,sys,numpy as np
import run as r,accelerated as opt
P=Path(__file__).resolve().parent;D=P.parent;m=opt.coupled;x=opt.x;q108=m.q108;count=0;worst={}
def ck(v,name):
 global count
 assert v,name;count+=1
def err(a,b,tol,k):
 v=float(np.max(abs(np.asarray(a)-np.asarray(b)),initial=0));worst[k]=max(worst.get(k,0.),v);ck(v<=tol,(k,v,tol))
def exact(a,b,k):ck(r.bits(a,b),k)
def sp(q):return np.stack((q[:,:,0]-q[:,:,5],q[:,:,6],np.maximum(q[:,:,5]-q[:,:,6]-q[:,:,7],0.),q[:,:,7]),axis=2)

def independent_book(q,s,T,z,xyz,mesh,omega):
 sig=q[:,:,0];d=sig-q[:,:,5];v=q[:,:,6];pi=m.G*sig[:,1];pb=m.G*sig.sum(axis=1)
 h=(m.p.R*d[:,0]+m.p.Rv*v[:,0])*T[:,0]/(m.G*sig[:,0])*np.log(pb/pi)
 E=q[:,:,4]+m.G*z[:,None]*sig+np.column_stack((-pi*h,pi*h));rel=np.cross(xyz[:,None,:],q[:,:,1:4])[:,:,2]*mesh.radius;lever=np.sum(xyz[:,:2]**2,axis=1)*omega*mesh.radius**2
 J=rel+lever[:,None]*sig;Jg=lever*s[:,0]+s[:,3];book=np.column_stack((d.sum(axis=1),q[:,:,5].sum(axis=1)+s[:,0],E.sum(axis=1)+s[:,1]+s[:,2]+m.G*z*s[:,0],J.sum(axis=1)+Jg))
 return h,pi,E,J,Jg,book

def audit_raw_stage(a,mesh,z,omega,p0,clouds,cfg):
 rec=a['record'];dt=float(rec[0]);q0=a['pre_q'];s0=a['pre_s'];q=a['post_q'];s=a['post_s'];ql=a['qlocal'];A=mesh.area
 with opt.scoped(p0,clouds=clouds,candidate=False):base=m.step(q0,s0,z,mesh,rec,omega,p0=p0,**cfg)
 with opt.scoped(p0,clouds=clouds,candidate=True):candidate=m.step(q0,s0,z,mesh,rec,omega,p0=p0,**cfg)
 r.same_step(base,candidate,'actual full sampled step')
 exact(q,candidate[0],'sample q');exact(s,candidate[1],'sample ground');exact(ql,candidate[3]['qlocal'],'sample local handoff')
 for k,v in candidate[2].items():exact(a[k],np.asarray(v,dtype='<f8'),('sample full led',k))
 pred=q0.copy()
 for k in ('mix','fall','rad','ground'):pred+=a[k+'_dq']
 err(pred,ql,1e-6,'local q8 book');err(s[:,0]-s0[:,0],a['ice_settled']+a['liquid_settled']+a['deposited']-a['evaporated'],1e-12,'surface water transfer');err(s[:,1]-s0[:,1],a['surfaceHeat']+a['condensate_energy']+a['vapour_energy'],1e-7,'surface enthalpy transfer');err(s[:,2]-s0[:,2],a['deepHeat'],1e-7,'deep enthalpy transfer')
 # Independent finite constituent scatter across each actual shared face.
 dq=sp(q)-sp(ql)-a['h_phase_delta'];face=np.zeros_like(dq);np.add.at(face,mesh.l,-a['h_Fspecies']);np.add.at(face,mesh.r,a['h_Fspecies']);err(dq,dt*face/A[:,None,None],2e-12,'shared spherical finite phase flux')
 _,geo=q108.geometry(ql,z,p0);prod=geo['Pi']*geo['h']-a['pre_Pi']*a['pre_h'];work=sum(a[k+'_work']+a[k+'_phi']for k in ('mix','fall','rad','ground'));err(prod,work,4e-6,'local paired pressure product');err(a['post_Pi']*a['post_h']-geo['Pi']*geo['h'],a['h_work']+a['h_phi'],4e-6,'horizontal paired pressure product')
 if clouds:
  op=a['cloudTau'].sum(1)>0.;ck(np.array_equal(a['cloudActive']>0,op),'cloud activity exact');ck(np.all(a['cloudTau']>=0.),'cloud tau nonnegative');err(a['cloudSWDelta'][~op],0.,0.,'no cloud SW delta clear');err(a['cloudLWDelta'][~op],0.,0.,'no cloud LW delta clear')
 now=x.snap(q,s,z,mesh,omega,p0);return r.full_digest(q,s,candidate[2],candidate[3],now)

def main():
 report=json.loads((P/'results.json').read_text());bench=json.loads((P/'benchmark.json').read_text())
 for f,h in report['sourceSHA'].items():ck(r.sha((D/f).read_bytes())==h,'source hash')
 for family,b in bench.items():
  init,samples,case,sources=r.archived_stages(family);ck(sources==b['sourceSHA'],'benchmark source hash');cfg=b['cnf'];omega=b['omega']
  for mode in ('baseline','batch','combined'):
   _,out,hashes,stats=r.run_sample(init,samples,cfg,omega,family=='cloud',mode,save=True);ck(hashes==b['hashes'],'benchmark full archive stage replay')
   for j,st in enumerate(samples):
    q,s,led,d=out[j];exact(q,st['post_q'],'prior stage q');exact(s,st['post_s'],'prior stage s');exact(d['qlocal'],st['qlocal'],'prior qlocal');
    for k,v in led.items():exact(np.asarray(v,dtype='<f8'),st[k],('prior stage ledger',k))
  for mode,rows in b['timings'].items():
   ck(len(rows)==3,'three measured repetitions')
   for k in ('cpu','stepCPU','wall'):ck(min(v[k]for v in rows)>0.,'positive timing');err(np.median([v[k]for v in rows]),b['medians'][mode][k],1e-15,'median')
  for k in ('batch','combined'):err(b['medians'][k]['cpu']/b['medians']['baseline']['cpu'],b['ratio'][k],1e-15,'paired ratio')
 # Optional memory-bounded wet-row batch: independently replay each prior
 # sample with exact candidate mode and compare all stored field digests.
 chunk=json.loads((P/'chunk.json').read_text())
 for family,b in chunk.items():
  init,samples,case,sources=r.archived_stages(family);z,mesh,p0=init;cfg={k:v for k,v in case['config'].items()if k not in ('scenario','seed','eps','velocity')}
  with opt.scoped(p0,clouds=family=='cloud',candidate=True,cache=False,wet_chunk=64):
   for j,st in enumerate(samples):
    out=m.step(st['pre_q'],st['pre_s'],z,mesh,st['record'],case['omega'],p0=p0,**cfg);ck(r.full_digest(*out)==b['fullDigests'][j]==bench[family]['hashes'][j],'wet64 full exact stage digest')
  for mode,rows in b['timings'].items():
   ck(len(rows)==3,'wet64 three repetitions');err(np.median([v['cpu']for v in rows]),b['medians'][mode]['cpu'],1e-15,'wet64 median')
  err(b['medians']['wet64']['cpu']/b['medians']['full']['cpu'],b['ratio'],1e-15,'wet64 ratio');ck(b['memory']['wet64']['peak']<b['memory']['full']['peak'],'bounded peak allocation')
 for name,c in report['cases'].items():
  for rec in report['archive'][name]:
   pp=P/rec['name'];ck(pp.stat().st_size==rec['size'] and rec['size']<800000 and r.sha(pp.read_bytes())==rec['sha256'],'archive file hash')
   with np.load(pp,allow_pickle=False)as f:
    ck(set(f.files)==set(rec['arrays']),'archive field set')
    for k,v in rec['arrays'].items():ck(list(f[k].shape)==v['shape'] and r.sha(f[k].tobytes())==v['sha256'],'archive raw hash')
  q0,s0,z,mesh,p0,bank,support,ids=x.init(c['scenario']);omega=c['omega'];A=mesh.area;la=A.astype(np.longdouble);xyz=mesh.xyz;cfg={k:v for k,v in c['config'].items()if k not in ('scenario','seed','eps','velocity')};clouds=c['clouds']
  with np.load(P/(name+'-cumulative.npz'),allow_pickle=False)as f:
   exact(f['initial_q'],q0,'original same opening q');exact(f['initial_s'],s0,'original same opening ground');exact(f['bank'],bank,'one finite original bank');exact(f['z'],z,'MOLA');B=[]
   for side in ('initial','final'):
    q=f[side+'_q'];s=f[side+'_s'];T=f[side+'_T'];h,pi,E,J,Jg,book=independent_book(q,s,T,z,xyz,mesh,omega);B.append(np.sum(la[:,None]*book,axis=0,dtype=np.longdouble));err(sp(q),f[side+'_species'],1e-12,'constituents');err(pi,f[side+'_Pi'],1e-12,'Pi');err(h,f[side+'_h'],1e-10,'thickness');err(E,f[side+'_E'],3e-7,'layer E');err(J/(q[:,:,0]*mesh.radius*400.),f[side+'_J']/(q[:,:,0]*mesh.radius*400.),2e-15,'axis J');err(Jg,f[side+'_groundJ'],1e-4,'ground J');ck(np.min(sp(q))>=0 and np.all(T>=155) and np.all(T<=310),'bounded atmosphere')
   delta=B[1]-B[0];delta[2]-=la@(f['I_ASR']-f['I_OLR']);delta[3]-=f['I_h_St'].sum(dtype=np.longdouble);denom=[abs(B[0][0]),max(1.,abs(B[0][1])),abs(B[0][2]),abs(B[0][0])*mesh.radius*400.];err(delta/denom,0.,2e-11,'independent whole air+ground ledger');err((delta[2]+omega*delta[3])/(B[0][2]+omega*B[0][3]),0.,2e-11,'independent inertial ledger')
   stats=f['stats'];cols={k:i for i,k in enumerate(c['statColumns'])};ck(len(stats)==len(c['acceptedDigests'])==len(c['fullDigests'])==c['steps'],'full stage count');err(stats[:,cols['seconds']],np.cumsum(stats[:,cols['dt']]),1e-9,'time accumulation');err(stats[:,cols['groundWaterKg']]+stats[:,cols['lowerVapourKg']:cols['upperLiquidKg']+1].sum(1),c['bankKg'],max(1.,c['bankKg'])*1e-12,'finite every-stage water');ck(np.max(stats[:,2:7])<2e-11,'each accepted stage ledger')
   if c['priorArchiveExact']:
    family='cloud' if clouds else 'clear';path,old,pc,pack=r.prior_sources(family);ck(c['acceptedDigests']==pc['acceptedDigests'],'historical all q/s digests exact');ck(c['baselineAllFullDigestsMatch'],'complete direct parity')
    with np.load(path/(old+'-cumulative.npz'),allow_pickle=False) as g:
     for k in f.files:exact(f[k],g[k],('historical full cumulative',k))
   if c['status']=='rejected':
    rec=c['failure']['record'];q=f['final_q'];s=f['final_s']
    for candidate in (False,True):
     qcopy=q.copy();scopy=s.copy()
     with opt.scoped(p0,clouds=clouds,candidate=candidate):
      try:m.step(q,s,z,mesh,rec,omega,p0=p0,**cfg)
      except (ValueError,RuntimeError,ArithmeticError) as e:ck(type(e).__name__==c['failure']['exceptionType'] and str(e)==c['failure']['message'],'same rejected guard');exact(qcopy,q,'rejected no air mutation');exact(scopy,s,'rejected no ground mutation')
      else:raise AssertionError('last rejected accepted')
  for meta in report['archive'][name]:
   if '-stage' not in meta['name']:continue
   with np.load(P/meta['name'],allow_pickle=False)as a:
    idx=int(a['index']);h=audit_raw_stage(a,mesh,z,omega,p0,clouds,cfg);ck(h==c['fullDigests'][idx],'all sampled full hashes independently reconstructed')
  # Optional entire candidate re-execution (default verified raw samples and
  # full historical q/s and cumulative; sol replay may be expensive).
  if '--full' in sys.argv and c['priorArchiveExact']:
   replay=r.trajectory('verify_'+name,c['scenario'],c['requestedSeconds'],c['dt'],clouds=clouds,candidate=True,adaptive=c['adaptive'])
   ck(replay[0]['fullDigests']==c['fullDigests'],'complete actual candidate replay')
 # Cache mutation/shape/parameter guards; candidate never returns old mutable
 # result when input changes, invalid requests cannot hit a valid cache key.
 q,s,z,mesh,p0,*_=x.init('cold_seed');q0=q.copy()
 with opt.scoped(p0,candidate=True,cache=True) as calls:
  b,ba=q108.geometry(q,z,p0);expected=b.copy();expectT=ba['T'].copy();b[0,0,0]+=1.;ba['T'][0,0]+=100.;c,ca=q108.geometry(q,z,p0);exact(c,expected,'cache output mutation isolated');exact(ca['T'],expectT,'cache geometry mutation isolated');ck(np.shares_memory(c,ca['s']),'original s alias kept');ck(calls['hits']>0,'actual cache hit')
  bad=q.copy();bad[0,0,0]=-1.
  for Q,Z,pp in ((bad,z,p0),(q,z+np.nan,p0),(q,z,dataclasses.replace(p0,g=7.1))):
   try:q108.geometry(Q,Z,pp)
   except ValueError:ck(True,'invalid cached geometry rejected')
   else:raise AssertionError('invalid cached geometry accepted')
  exact(q,q0,'no input mutation')
 ck(m.heat is opt.BASE_HEAT and m.spectral is opt.BASE_SPECTRAL and q108.geometry is opt.prior.opt.BASE_GEOMETRY,'scope restored')
 # Direct actual spectral dispatch: malformed wet-column trace, temperature,
 # surface temperature and midpoint pressures must refuse both exact paths.
 with np.load(P/'seeded_cloud10800-stage4.npz')as ar:
  q=ar['pre_q'];g=ar['pre_s'];qq,a=q108.geometry(q,z,p0);Ts=m.ground.surface_decode(g,p0,m.CS,m.CD)[0]
  i=int(np.flatnonzero(np.any(qq[:,:,5]>0.,axis=1))[0]);qa=qq.copy();qa[i,:,5]=qa[i,:,0]*.03;at=dict(a);at['T']=a['T'].copy();at['T'][i,0]=100.;ts=Ts.copy();ts[i]=501.;qp=qq.copy();qp[i]*=.00001
  for Q,A,TT in ((qa,a,Ts),(qq,at,Ts),(qq,a,ts),(qp,a,Ts)):
   messages=[]
   for fn in (opt.BASE_SPECTRAL,opt.spectral):
    try:fn(Q,A,TT,p0)
    except (ValueError,ArithmeticError,AssertionError)as e:messages.append((type(e).__name__,str(e)))
    else:raise AssertionError('malformed spectral request accepted')
   ck(messages[0]==messages[1],'same malformed spectral guard')
 # Actual preflight 300s acoustic rejection both modes (atomic).
 q,s,z,mesh,p0,*_=x.init('cold_seed');rec=m.q101.q83.forcing(300.,300.)[0]
 for candidate in (False,True):
  q0=q.copy();s0=s.copy()
  with opt.scoped(p0,candidate=candidate):
   try:m.step(q,s,z,mesh,rec,p0=p0)
   except ValueError as e:ck(str(e)=='acoustic/Coriolis bound','same actual 300s guard');exact(q0,q,'air unchanged');exact(s0,s,'ground unchanged')
   else:raise AssertionError('300s accepted')
 # Independent actual heldout seeded cloud cold_surface, datum/omega changed.
 cfg=dict(K=432.1,r=2.7e-6,k=3e-7);omega=-6.1e-5;ini=x.init('cold_surface',eps=-.0021,seed=(.14,.33),omega=omega,zoff=100000.,datum=42000.);q,s,z,mesh,p0=ini[:5];recs=m.q101.q83.forcing(211.,79.);held=[]
 bq,bs=q.copy(),s.copy();cq,cs=q.copy(),s.copy()
 with opt.scoped(p0,candidate=False):
  for rec in recs:
   o=m.step(bq,bs,z,mesh,rec,omega,p0=p0,**cfg);held.append(o);bq,bs=o[:2]
 with opt.scoped(p0,candidate=True)as stats:
  for rec,old in zip(recs,held):
   o=m.step(cq,cs,z,mesh,rec,omega,p0=p0,**cfg);r.same_step(old,o,'heldout full state/led/diag');cq,cs=o[:2];ck(True,'heldout exact stage')
 out=dict(checks=count,maxResiduals=worst,heldoutActual=dict(seconds=211.,dt=79.,omega=omega,geometry=stats,stages=len(recs),finalSHA=r.digest({'q':cq,'s':cs})),fullReplay='--full' in sys.argv,scope='Actual prior matched and raw independently checked; exact cache/guards; no IX')
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(count,worst,out['heldoutActual'],flush=True)
if __name__=='__main__':main()
