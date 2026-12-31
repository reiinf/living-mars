"""Actual Q150/Q145 archive optical stage replay, exact source and holdouts."""
from pathlib import Path
import numpy as np,json,time,statistics,tracemalloc,gc,hashlib,sys
import exact as e
P=e.P;D=e.D;O=e.O;C=e.C;Q=e.Q;K=e.K;coupled=e.coupled
class Captured(Exception):pass
def capture(path):
 path=D/path;family=path.name.split('-')[0];cfg=json.loads((path.parent/(family+'.json')).read_text());m,z,*_=C.q101.inputs();capture={}
 def hook(q,s,N,z,m,record,omega,enabled,p0=e.P0):
  # Capture exact pre-radiation q/N from real Q145 source-derived Q150 step.
  qq,geo=Q.geometry(q,z,p0);Ts,Td,_=C.ground.surface_decode(s,p0,C.CS,C.CD);S=C.q101.q83.sun(m,record);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
  capture.update(raw_q=q.copy(),q=qq.copy(),s=s.copy(),N=N.copy(),T=geo['T'].copy(),Ts=Ts.copy(),Td=Td.copy(),S=S.copy(),mu=S/record[3],alb=alb,record=np.asarray(record).copy(),z=z.copy(),xyz=m.xyz.copy())
  raise Captured
 gg=coupled.run_step.__globals__;old=gg['broadband_heat'];gg['broadband_heat']=hook
 try:
  with np.load(path,allow_pickle=False)as f:
   try:coupled.run_step(f['q0'],f['s0'],f['N0'],f['Ng0'],z,m,f['record'],C.OMEGA,alpha=cfg['alpha'],fall=True,broadband=True)
   except Captured:pass
   else:raise AssertionError('no radiation capture')
 finally:gg['broadband_heat']=old
 assert capture and Q.geometry is K.K.base_geometry
 I=O.q125().ice # actual scalar, compute frozen ice from raw captured q
 ice=capture['q'][:,:,5]-capture['q'][:,:,6]-capture['q'][:,:,7];ice=np.maximum(ice,0);N=capture['N'][:,:,2];R=np.zeros_like(ice)
 for i,j in np.argwhere(ice>0):R[i,j]=(O.CORE**3+float(ice[i,j])/(4*np.pi/3*O.RHO*float(N[i,j]))*1e18)**(1/3)
 capture.update(I=ice,R=R);return capture,m,z
def heat(cap,m,z,mode):
 e.reset()
 with K.scoped(),e.scoped(mode):
  return coupled.broadband_heat(cap['raw_q'],cap['s'],cap['N'],z,m,cap['record'],C.OMEGA,True,e.P0)
def flat(out):
 return dict(q=out[0],s=out[1],**{'led_'+k:v for k,v in out[2].items()},**out[3])
def compare(a,b):
 x,y=flat(a),flat(b);assert x.keys()==y.keys()
 for k,v in x.items():assert e.bits(v,y[k]),(k,np.max(abs(np.asarray(v)-np.asarray(y[k]))))
def digest(a):
 return {k:hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()for k,v in sorted(flat(a).items())}
# Stack tuple precisely; one function call per active layer except actual LRU.
def props(cap,mode):
 idx=np.argwhere(cap['I']>0);e.reset();ans=[]
 with e.scoped(mode):
  for i,j in idx:
   sw,b,tail=O.properties(float(cap['T'][i,j]),float(cap['R'][i,j]));ans.append(np.vstack((sw,b,tail)))
 return idx,np.asarray(ans)
def save(name,items):
 p=P/(name+'.npz');np.savez_compressed(p,**items);assert p.stat().st_size<800000;return dict(file=p.name,size=p.stat().st_size,sha256=e.sha(p),arrays={k:dict(shape=list(np.shape(v)),sha256=hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest())for k,v in items.items()})
def timing(fn):
 st=time.process_time();w=time.perf_counter();a=fn();return a,dict(cpu=time.process_time()-st,wall=time.perf_counter()-w)
def memory(fn):
 gc.collect();tracemalloc.start();tracemalloc.reset_peak();r=fn();cur,peak=tracemalloc.get_traced_memory();tracemalloc.stop();return dict(current=cur,peak=peak,returnedBytes=sum(np.asarray(v).nbytes for v in flat(r).values()))
def old_archive(path,base):
 if not path.startswith('Q-150/'):return None
 with np.load(D/path,allow_pickle=False)as a:
  out=flat(base);fields=[k for k in base[3]if k in a];maxdiff={k:float(np.max(abs(np.asarray(out[k])-a[k])))for k in fields}
  # Original Q150 stage ledger before ground exchange and horizontal/phase.
  for k in base[2]:
   if 'rad_'+k in a:maxdiff['rad_'+k]=float(np.max(abs(np.asarray(base[2][k])-a['rad_'+k])))
  assert max(maxdiff.values())<1e-8,(path,maxdiff)
 return maxdiff
def run():
 report=dict(scope='Actual Q144 compiled exact batch and native recurrence reuse in actual Q150 Q145 optical stage. No interpolated lookup.',sources=e.SOURCE,cache=e.CACHE,case={},holdout={},benchmark={},standalone={})
 # Largest actual archived Q150 mixed 320-cell radiant input. Separate
 # held families and thinner stages explicitly not used to select optimization.
 paths=['Q-150/heldslow-last.npz','Q-150/heldfast-step0.npz','Q-150/heldfast-last.npz','Q-150/perislow-last.npz','Q-145/heldslow-step8.npz','Q-145/perifast-step8.npz','Q-145/perislow-step17.npz']
 for j,path in enumerate(paths):
  cap,m,z=capture(path);name=path.replace('/','_').replace('.npz','');base=heat(cap,m,z,'base');bt=heat(cap,m,z,'batch');re=heat(cap,m,z,'reuse');compare(base,bt);compare(base,re);orig=old_archive(path,base);idx,a=props(cap,'base');_,b=props(cap,'batch');_,c=props(cap,'reuse');assert e.bits(a,b)and e.bits(a,c),(path,float(np.max(abs(a-c))))
  info=dict(source=path,sourceSHA=e.sha(D/path),cells=320,cloudCells=int(np.count_nonzero(cap['I'].sum(1)>0)),activeLayers=len(idx),T=[float(cap['T'][tuple(idx.T)].min()),float(cap['T'][tuple(idx.T)].max())],radius=[float(cap['R'][tuple(idx.T)].min()),float(cap['R'][tuple(idx.T)].max())],exact=True,sourceReplayResidual=orig,fieldSHA=digest(base))
  # Archive q/s/N inputs and complete radiation outputs, no recurrence table.
  info['archive']=save(name,dict(**cap,active=idx,moments=a,**{'result_'+k:v for k,v in flat(base).items()}))
  report['case' if j==0 else 'holdout'][name]=info
  print('EXACT',name,info['activeLayers'],info['radius'],flush=True)
  if j==0:
   times={x:[]for x in ('base','batch','reuse')}
   for order in (('base','batch','reuse'),('reuse','base','batch'),('batch','reuse','base')):
    for method in order:
     x,t=timing(lambda:heat(cap,m,z,method));compare(base,x);times[method].append(t);print('TIMING',method,t,flush=True)
   med={k:{f:statistics.median(v[f]for v in rows)for f in ('cpu','wall')}for k,rows in times.items()};mem={k:memory(lambda:heat(cap,m,z,k))for k in times}
   # Explicitly compare per-property cost (actual frozen layers) and exact
   # repeated-coordinate cache benefit; cold benchmark resets both caches.
   pt={k:[]for k in times}
   for order in (('base','batch','reuse'),('batch','reuse','base'),('reuse','base','batch')):
    for method in order:
     (_,v),t=timing(lambda:props(cap,method));assert e.bits(v,a);pt[method].append(t)
   pmed={k:statistics.median(v['cpu']for v in rows)for k,rows in pt.items()}
   report['benchmark']=dict(case=name,stageTimings=times,stageMedian=med,stageRatio={k:med[k]['cpu']/med['base']['cpu']for k in ('batch','reuse')},stageMemory=mem,propertyTimings=pt,propertyMedianCPU=pmed,propertyRatio={k:pmed[k]/pmed['base']for k in ('batch','reuse')})
   print('BENCH',report['benchmark'],flush=True)
  (P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 # Mathematical optics holdout, above 35um only optical moments. Q143
 # actual radius/temperature/ice/count terminal rows, not forced coupling.
 source='Q-143/states.npz';arr={}
 with np.load(D/source)as f:
  for case in ('case0_dynamic','case2_dynamic','case4_dynamic','case5_dynamic','case6_dynamic','case7_dynamic'):
   row=f[case+'_hist'][-1];T,r,I,N=map(float,row[[2,6,8,10]]);r*=1e6
   a=e.BASE_RAW(T,r);b=e.candidate_raw(T,r);assert all(e.bits(x,y)for x,y in zip(a,b))
   arr[case]=np.vstack(a);report['standalone'][case]=dict(T=T,r=r,I=I,N=N,dragDomain=r<=35,source=source,sourceSHA=e.sha(D/source),exact=True)
   print('STANDALONE',case,T,r,flush=True)
 report['standaloneArchive']=save('standalone',arr)
 (P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
