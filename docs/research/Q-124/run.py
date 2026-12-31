"""Matched actual Q114 trajectories and exact stage/ledger comparison, timing separated from hashing."""
import accelerated as opt
import numpy as np
import hashlib,json,time,statistics,zlib,cProfile,pstats,contextlib
from pathlib import Path
P=Path(__file__).resolve().parent;D=P.parent;x=opt.x;m=opt.coupled
CONFIGS={
 'dry_heat':dict(scenario='dry_heat',seconds=600.,eps=0.,velocity=False,K=0.,k=0.,fall=False,settle=False),
 'source_off':dict(scenario='source_off',seconds=600.,k=0.),
 'cold_seed':dict(scenario='cold_seed',seconds=1200.),
 'cold_surface':dict(scenario='cold_surface',seconds=600.),
 'warm':dict(scenario='warm',seconds=1200.)}

def sha(x):return hashlib.sha256(x).hexdigest()
def digest(fields):
 h=hashlib.sha256()
 for k in sorted(fields):
  v=np.asarray(fields[k]);h.update(k.encode()+b'\0'+str(v.dtype).encode()+b'\0'+str(v.shape).encode()+b'\0'+np.ascontiguousarray(v).tobytes())
 return h.hexdigest()
def bits(a,b):
 a,b=np.asarray(a),np.asarray(b);return a.dtype==b.dtype and a.shape==b.shape and a.tobytes()==b.tobytes()

def initialize(config):
 c=config.copy();seconds=c.pop('seconds',1200.);dt=c.pop('dt',100.);omega=c.pop('omega',m.OMEGA)
 initialargs={k:c.pop(k) for k in list(c) if k in ('scenario','eps','velocity','seed','zoff','datum')}
 init=x.init(omega=omega,**initialargs);records=m.q101.q83.forcing(seconds,dt)
 return init,records,omega,c

def trajectory(init,records,omega,opts,*,save=False,profile=False):
 q,s,z,mesh,p0,bank,support,ids=init;q=q.copy();s=s.copy();A=mesh.area;la=A.astype(np.longdouble)
 start=time.process_time();wall=time.perf_counter();initial=x.snap(q,s,z,mesh,omega,p0);B0=np.sum(la[:,None]*initial['book'],axis=0,dtype=np.longdouble)
 denom=np.array([max(1.,abs(B0[0])),max(1.,abs(B0[1])),max(1.,abs(B0[2])),max(1.,abs(B0[0])*mesh.radius*400.)],np.longdouble)
 I={};stages=[];hashes=[];errmax=np.zeros(5);cpu=0.;last=initial
 pr=cProfile.Profile() if profile else None
 if pr:pr.enable()
 for j,rec in enumerate(records):
  before=last
  now=time.process_time();q,s,led,d=m.step(q,s,z,mesh,rec,omega,p0=p0,**opts);cpu+=time.process_time()-now
  last=x.snap(q,s,z,mesh,omega,p0)
  for key,val in led.items():
   if key in ('fallRate','fallV','fallKn','fallRe','settleRate','settleV','settleKn','settleRe','spectralPressure','mixConductance','mixRelax','mixGeometry','groundActive') or key.endswith(('_error','_product')):continue
   v=np.asarray(val,np.longdouble)
   if key in ('h_F','h_FE','h_Fspecies','h_FJP','h_FJA','h_St','h_Si'):v=v*rec[0]
   I[key]=I.get(key,0)+v
  B=np.sum(la[:,None]*last['book'],axis=0,dtype=np.longdouble);dB=B-B0;toa=la@(I['ASR']-I['OLR']);terrain=I['h_St'].sum(dtype=np.longdouble);dB[2]-=toa;dB[3]-=terrain
  err=np.asarray(abs(dB)/denom,float);inertial=float(abs(dB[2]+omega*dB[3])/max(1.,abs(B0[2]+omega*B0[3])));errmax=np.maximum(errmax,np.r_[err,inertial]);assert max(errmax)<2e-11
  if save:
   h=dict(state=digest({'q':q,'s':s}),ledger=digest(led),diagnostic=digest(d),book=digest(last));hashes.append(h)
   if j in (0,len(records)-1):stages.append(dict(index=j,record=rec,qlocal=d['qlocal'],**{'pre_'+k:v for k,v in before.items()},**{'post_'+k:v for k,v in last.items()},**led,**{'diag_'+k:v for k,v in d.items() if k!='qlocal'}))
 if pr:pr.disable()
 end=time.process_time();measurement=dict(total_cpu_s=end-start,step_cpu_s=cpu,wall_s=time.perf_counter()-wall)
 fields=dict(**{'initial_'+k:v for k,v in initial.items()},**{'final_'+k:v for k,v in last.items()},**{'I_'+k:np.asarray(v,float) for k,v in I.items()},area=A,xyz=mesh.xyz,z=z,bank=bank,support=support,ids=ids)
 result=dict(fields=fields,stages=stages,hashes=hashes,measurement=measurement,finalSHA=digest(last),rowResidual=errmax.tolist())
 if pr:
  st=pstats.Stats(pr);target={'step','fast_step','geometry','fast_geometry','equilibrium','fast_equilibrium','ground_exchange','exchange','heat','spectral','layers_lw','moist_lw','surface_decode','fast_surface_decode','vapour_offset','offset','vertical_mix','vertical_fall','account','book','brentq','_T','phase_enthalpy','sat_v','surface_key'}
  rows={}
  for (f,l,name),(cc,nc,tt,ct,_) in st.stats.items():
   if name in target:
    k=Path(f).name+':'+name;v=rows.setdefault(k,dict(calls=0,self_s=0.,inclusive_s=0.));v['calls']+=nc;v['self_s']+=tt;v['inclusive_s']+=ct
  result['profile']=dict(total_calls=st.total_calls,wall_profile_s=st.total_tt,functions=rows)
 return result

def check_archive(name,a):
 hashes={};p=D/'Q-114'/f'{name}-cumulative.npz'
 with np.load(p,allow_pickle=False) as f:
  for k,v in a['fields'].items():assert bits(np.asarray(v,dtype='<f8'),f[k]),(name,'original cumulative',k)
 hashes[p.name]=sha(p.read_bytes())
 for i,stage in enumerate(a['stages']):
  p=D/'Q-114'/f'{name}-stage{i}.npz'
  with np.load(p,allow_pickle=False) as f:
   for k,v in stage.items():
    if k.startswith('diag_'):continue
    assert bits(np.asarray(v,dtype='<f8'),f[k]),(name,'original stage',i,k)
  hashes[p.name]=sha(p.read_bytes())
 return hashes

def packet(fields):
 # 11 exact binary64 view fields, no interpolation or paint/IPC claim.
 q=fields['final_q'];s=fields['final_s'];T=fields['final_T'];sp=fields['final_species'];u=q[:,:,1:4]/q[:,:,0,None];v=np.linalg.norm(u,axis=2)
 Ts=opt.ground.surface_decode(s,m.p,m.CS,m.CD)[0]
 return np.ascontiguousarray(np.column_stack((T,Ts,fields['final_Pi'],fields['final_h'],sp[:,:,1:].sum(axis=(1,2)),sp[:,:,2:].sum(axis=(1,2)),s[:,0],v,s[:,3])),dtype='<f8')

def packet_cost(fields):
 pack=[];comp=[];de=[]
 for i in range(24):
  t=time.perf_counter_ns();p=packet(fields);raw=p.tobytes();pack.append(time.perf_counter_ns()-t)
  t=time.perf_counter_ns();compressed=zlib.compress(raw,1);comp.append(time.perf_counter_ns()-t)
  t=time.perf_counter_ns();assert zlib.decompress(compressed)==raw;de.append(time.perf_counter_ns()-t)
 return dict(names=['Tl_K','Tu_K','Ts_K','Pi_Pa','h_m','column_water','column_condensate','surface_water','wind_lower','wind_upper','surface_rel_J'],shape=list(p.shape),bytes=len(raw),zlib1_bytes=len(compressed),sha256=sha(raw),pack_ns=pack,zlib_ns=comp,decompress_ns=de),p

def check_match(base,candidate):
 assert candidate['hashes']==base['hashes'] and candidate['finalSHA']==base['finalSHA'] and candidate['rowResidual']==base['rowResidual']
 for k,v in base['fields'].items():assert bits(v,candidate['fields'][k]),k
 for i,(b,c) in enumerate(zip(base['stages'],candidate['stages'])):
  for k,v in b.items():assert bits(v,c[k]),(i,k)

def main():
 report=dict(scope='Actual Q114 320 cells finite coupled research; source Q118 retarget plus exact scalar memo; no IX',sourceSHA=opt.EXPECTED,environment=dict(numpy=np.__version__,threads='OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1'),cases={})
 for name,cfg in CONFIGS.items():
  init,recs,omega,opts=initialize(cfg);p0=init[4];base=trajectory(init,recs,omega,opts,save=True)
  with opt.exact_session(p0,extended=False,probe=True) as intermediatecounts:intermediate=trajectory(init,recs,omega,opts,save=True)
  check_match(base,intermediate)
  with opt.exact_session(p0,probe=True) as counts:candidate=trajectory(init,recs,omega,opts,save=True)
  check_match(base,candidate);old=check_archive(name,base)
  timings=dict(baseline=[],candidate=[])
  for i in range(3):
   for mode in ('baseline','candidate') if i%2==0 else ('candidate','baseline'):
    with opt.exact_session(p0) if mode=='candidate' else contextlib.nullcontext():r=trajectory(init,recs,omega,opts)
    assert r['finalSHA']==base['finalSHA'];timings[mode].append(r['measurement'])
  profiles={}
  for mode in ('baseline','candidate'):
   with opt.exact_session(p0) if mode=='candidate' else contextlib.nullcontext():r=trajectory(init,recs[:3],omega,opts,profile=True)
   profiles[mode]=r['profile']
  pc,pbuf=packet_cost(candidate['fields']);fields=candidate['fields'].copy();fields['packet']=pbuf
  files=[x.write_npz(P/(name+'-cumulative.npz'),fields)]
  # Upstream initial/final representative stages are matched exactly; save
  # one raw stage per case independently of upstream.
  files.append(x.write_npz(P/(name+'-last-stage.npz'),candidate['stages'][-1]))
  med={k:{f:statistics.median(v[f]for v in vs)for f in ('total_cpu_s','step_cpu_s','wall_s')}for k,vs in timings.items()}
  ratio=med['candidate']['total_cpu_s']/med['baseline']['total_cpu_s']
  report['cases'][name]=dict(config=cfg,steps=len(recs),stageHashes=base['hashes'],finalSHA=base['finalSHA'],archive=files,original_Q114_archive=old,probe=counts,intermediateProbe=intermediatecounts,timings=timings,medians=med,total_ratio=ratio,profile=profiles,snapshot=pc,globalResidual=candidate['rowResidual'])
  (P/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(name,ratio,med,counts,pc['bytes'],flush=True)
if __name__=='__main__':main()
