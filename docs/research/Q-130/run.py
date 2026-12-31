"""Actual Q125 sources, all-mode parity and 320-cell paired CPU benchmark."""
from pathlib import Path
import model as m,numpy as np
import hashlib,json,time,statistics,tracemalloc,gc,zipfile,io,cProfile,pstats,scipy
P=Path(__file__).resolve().parent;D=P.parent
MODES={'clear':dict(sw_active=False,lw_active=False,scattering=True),'sw_only':dict(sw_active=True,lw_active=False,scattering=True),'lw_abs':dict(sw_active=False,lw_active=True,scattering=False),'both':dict(sw_active=True,lw_active=True,scattering=True)}
sha=lambda b:hashlib.sha256(b).hexdigest()
def bits(a,b):
 a,b=np.asarray(a),np.asarray(b);return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()
def flat(a):return dict(q=a[0],s=a[1],**a[2],**a[3])
def hashes(a):
 return {k:dict(shape=list(np.shape(v)),dtype=str(np.asarray(v).dtype),sha256=sha(np.ascontiguousarray(v).tobytes()))for k,v in sorted(a.items())}
def compare(a,b):
 a,b=flat(a),flat(b);assert set(a)==set(b);out={}
 for k,v in a.items():
  d=np.max(abs(v-b[k]));assert bits(v,b[k]),(k,d)
  out[k]=float(d)
 return out

def load_actual(name):
 if name=='archive22':
  cases=json.loads((D/'Q-125/results.json').read_text())['cases'];rows=[];src={'Q-125/results.json':sha((D/'Q-125/results.json').read_bytes())}
  for x in cases:
   f=D/'Q-125'/x['archive']['name'];src[str(f.relative_to(D))]=sha(f.read_bytes())
   assert src[str(f.relative_to(D))]==x['archive']['sha256']
   with np.load(f,allow_pickle=False) as a:rows.append((a['q'],a['s'][0],x['z'],x['S'],x['mu'],x['alb']))
  a=tuple(map(np.asarray,zip(*rows)));return a,src,cases
 # All 320 consecutive actual Q114 cells, final state not manufactured mix.
 family,t,label={'sphere_cold_seed':('cold_seed',1200.,'final'), 'sphere_cold_surface':('cold_surface',600.,'final'),'sphere_dry':('dry_heat',600.,'final')}[name]
 p=D/'Q-114'/f'{family}-cumulative.npz';mesh,*_=m.Q.inputs();rec=m.base.q119.forcing_at(t,30.);S=m.Q.q83.sun(mesh,rec);mu=S/rec[3];lat=np.degrees(np.arcsin(mesh.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
 with np.load(p,allow_pickle=False) as f:q=f[label+'_q'];s=f[label+'_s'];z=f['z'];assert np.array_equal(f['xyz'],mesh.xyz)
 return (q,s,z,S,mu,alb),{str(p.relative_to(D)):sha(p.read_bytes())},dict(family=family,label=label,time=t,forcing=rec)

def chunked_heat(*args,dt=30.,chunk=64,**opts):
 n=len(args[0]);rows=[m.heat(*(a[i:i+chunk] for a in args),dt,**opts)for i in range(0,n,chunk)]
 return np.concatenate([r[0]for r in rows]),np.concatenate([r[1]for r in rows]),{k:np.concatenate([r[2][k]for r in rows])for k in rows[0][2]},{k:np.concatenate([r[3][k]for r in rows])for k in rows[0][3]}

def select(a):
 q,s,z,S,mu,alb=a;I=m.ice(q).sum(1);out=[]
 for cloudy in (False,True):
  for day in (False,True):
   ids=np.flatnonzero(((I>0)==cloudy)&((S>0)==day));
   if len(ids):
    for i in [ids[np.argmin(I[ids])],ids[np.argmax(I[ids])],ids[len(ids)//2]]:
     if int(i) not in out:out.append(int(i))
 return np.array(sorted(out),int)

def archive(name,a,y,sample):
 q,s,z,S,mu,alb=a;arr=dict(q0=q,s0=s,z=z,S=S,mu=mu,alb=alb,sample=sample,r=y[0],ss=y[1],**y[2]);arr.update({k:v[sample] for k,v in y[3].items()});p=P/(name+'.npz')
 with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as zz:
  for k,v in sorted(arr.items()):
   v=np.asarray(v,dtype='<f8');assert np.all(np.isfinite(v));b=io.BytesIO();np.save(b,v,allow_pickle=False);info=zipfile.ZipInfo(k+'.npy',date_time=(1980,1,1,0,0,0));info.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(info,b.getvalue(),compresslevel=9)
 assert p.stat().st_size<800000
 return dict(name=p.name,size=p.stat().st_size,sha256=sha(p.read_bytes()),arrays=hashes({k:np.asarray(v,dtype='<f8')for k,v in arr.items()}))

def measure(fun,a,opts):
 st=time.process_time();wall=time.perf_counter();x=fun(*a,30.,**opts);return x,dict(cpu=time.process_time()-st,wall=time.perf_counter()-wall)
def measure_chunk(q,s,z,S,mu,alb,dt,**opts):return chunked_heat(q,s,z,S,mu,alb,dt=dt,chunk=64,**opts)

def memory(fun,a,opts):
 gc.collect();tracemalloc.start();tracemalloc.reset_peak();r=fun(*a,30.,**opts);current,peak=tracemalloc.get_traced_memory();tracemalloc.stop();return dict(traced_current_bytes=current,traced_peak_bytes=peak,returned_array_bytes=sum(np.asarray(v).nbytes for v in flat(r).values()))

def profile(fun,a,opts):
 pr=cProfile.Profile();pr.enable();fun(*a,30.,**opts);pr.disable();s=pstats.Stats(pr);target={'heat','scalar_heat','geometry','gas_tau','lw','sw','sw_slab','expm','delta','rt','stack','surface_decode','equilibrium','planck_full','planck_groups','brentq'};rows={}
 for (f,l,name),(cc,nc,tt,ct,_) in s.stats.items():
  if name in target:
   k=Path(f).name+':'+name;v=rows.setdefault(k,dict(calls=0,self_s=0.,inclusive_s=0.));v['calls']+=nc;v['self_s']+=tt;v['inclusive_s']+=ct
 return dict(total_calls=s.total_calls,wall_profiler_s=s.total_tt,functions=rows)

def run():
 report=dict(scope='Batch Q125 actual cloud heat, unchanged two-stream/phase law, research only',sourceSHA=m.EXPECTED,environment=dict(numpy=np.__version__,scipy=scipy.__version__,threads='OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1'),actual={},timings={})
 for name in ('archive22','sphere_cold_seed','sphere_cold_surface','sphere_dry'):
  a,src,meta=load_actual(name);n=len(a[0]);sample=select(a);modes=MODES if name in ('archive22','sphere_cold_seed') else {'both':MODES['both']}
  row=dict(n=n,sources=src,meta=meta,sample=sample.tolist(),cloudPositive=int(np.count_nonzero(m.ice(a[0]).sum(1)>0)),day=int(np.count_nonzero(a[3]>0)),tauRange=[float(np.min(m.K0*2.5*m.ice(a[0]))),float(np.max(m.K0*2.5*m.ice(a[0])))],modes={})
  for mode,opts in modes.items():
   b=m.scalar_heat(*a,30.,**opts);c=m.heat(*a,30.,**opts);err=compare(b,c);ch=chunked_heat(*a,dt=30.,chunk=64,**opts);compare(b,ch)
   if name=='archive22':
    for i,x in enumerate(meta):
     with np.load(D/'Q-125'/x['archive']['name'],allow_pickle=False)as f:
      for k,v in flat(c).items():
       yy=v[i:i+1] if k=='s' else v[i]
       assert bits(np.asarray(yy,dtype='<f8'),f[mode+'_'+k]),(mode,k,i,np.max(abs(yy-f[mode+'_'+k])))
   row['modes'][mode]=dict(fullHashes=hashes(flat(b)),allFields=len(err),maxAbsoluteDiff=max(err.values()),archive=archive(name+'-'+mode,a,c,sample))
   print('actual',name,mode,n,'exact',len(err),flush=True)
  report['actual'][name]=row
  # Separate three matched timings BOTH; repeat clear on full mixed sphere.
  for mode in ('both','clear') if name=='sphere_cold_seed' else ('both',):
   opts=MODES[mode];tim={k:[] for k in ('scalar','batch','chunk64')};expected=row['modes'][mode]['fullHashes']
   methods={'scalar':m.scalar_heat,'batch':m.heat,'chunk64':measure_chunk}
   for rep in range(3):
    for k in (('scalar','batch','chunk64'),('chunk64','batch','scalar'),('batch','scalar','chunk64'))[rep]:
     ans,t=measure(methods[k],a,opts);assert hashes(flat(ans))==expected;tim[k].append(t)
   med={k:{f:statistics.median(v[f]for v in rows)for f in ('cpu','wall')}for k,rows in tim.items()}
   rec=dict(n=n,measurements=tim,medians=med,batchRatio=med['batch']['cpu']/med['scalar']['cpu'],chunkRatio=med['chunk64']['cpu']/med['scalar']['cpu'])
   if name=='sphere_cold_seed' and mode=='both':
    rec['memory']={k:memory(fun,a,opts)for k,fun in methods.items()};rec['profile']={k:profile(fun,a,opts)for k,fun in methods.items() if k!='chunk64'}
   report['timings'][name+'-'+mode]=rec;print('timing',name,mode,med,rec['batchRatio'],rec['chunkRatio'],flush=True)
  (P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
