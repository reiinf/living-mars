"""Paired actual frozen optical columns, independently timed; not whole-planet speedup."""
import numpy as np,sys,json,time,statistics,psutil,threading,math
from scan import K,preheat
import importlib.util
spec=importlib.util.spec_from_file_location('q178_actual',__import__('pathlib').Path(__file__).with_name('experiment.py'));mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);Scope=mod.Scope
import accelerator as A
P=A.P
def main():
 a=preheat('tailbroad');m,z,*_=K.C.q101.inputs();I,N,T=a['I'],a['N'],a['T'];r=K.radius(I,N)*1e6;area=N*np.pi*(r*1e-6)**2;record=np.load(A.D/'Q-168/tailbroad-first.npz')['record'];S=K.C.q101.q83.sun(m,record);Ts,*_=K.C.ground.surface_decode(a['s'],K.p,K.C.CS,K.C.CD);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 # Actual tail row plus highest count of positive rows all area <1e-10
 # plus minimum active T. Distinct by actual archive, not synthetic.
 large=int(np.unravel_index(r.argmax(),r.shape)[0]);mask=I>0;trace=mask.any(axis=(1,2))&(np.max(area,axis=(1,2))<1e-10);dense=int(np.argmax(np.where(trace, mask.sum(axis=(1,2)),-1)));cold=int(np.argmin(np.min(np.where(mask,T[:,:,None],np.inf),axis=(1,2))));ids=list(dict.fromkeys([large,dense,cold]));assert len(ids)==3
 def run(mode):
  proc=psutil.Process();rss=[proc.memory_info().rss];stop=threading.Event()
  def sample():
   while not stop.wait(.02):rss.append(proc.memory_info().rss)
  th=threading.Thread(target=sample);th.start();ct=time.process_time();wt=time.perf_counter()
  try:
   with Scope(mode) as scope:
    from concurrent.futures import ThreadPoolExecutor
    def col(c):return K.optical_column(float(Ts[c]),T[c],a['q'][c],I[c],N[c],float(S[c]),float(S[c]/record[3]),float(alb[c]))[0]
    with ThreadPoolExecutor(max_workers=3) as pool:f=np.asarray(list(pool.map(col,ids)))
  finally:
   cpu=time.process_time()-ct;wall=time.perf_counter()-wt;stop.set();th.join();rss.append(proc.memory_info().rss)
  return f,dict(cpu=cpu,wall=wall,rssPeak=max(rss),rssStart=rss[0])
 R=dict(scope='3 actual optical columns only, cold coordinate caches, 3 paired repeats',cells=ids,positive=[int(mask[c].sum())for c in ids],pairs=[])
 for pair in range(3):
  b={}
  for mode in ('exact','hybrid')if pair%2==0 else ('hybrid','exact'):
   f,t=run(mode);b[mode]=dict(timing=t,flux=f.tolist());print(pair,mode,t,flush=True)
  d=float(np.max(abs(np.asarray(b['exact']['flux'])-np.asarray(b['hybrid']['flux']))));b['maxFluxError']=d;R['pairs'].append(b)
  (P/'benchmark.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
 R['median']={mode:{k:statistics.median(p[mode]['timing'][k]for p in R['pairs'])for k in ('cpu','wall','rssPeak')}for mode in ('exact','hybrid')};
 (P/'benchmark.json').write_text(json.dumps(R,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
