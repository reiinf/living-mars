import accelerated as a, numpy as np,time
for level in(2,3):
 for scenario in('contrast_source_off','contrast','cold_cloud'):
  q,z,m,p0,*_=a.x.init(level=level,scenario=scenario)
  def run():
   w=q.copy();out=[]
   st=time.process_time()
   for _ in range(6):
    w,d=a.m.step(w,z,m,50.,p0=p0);w,g=a.m.geometry(w,z,p0);out.append((w.copy(),d,g))
   return out,time.process_time()-st
  r,dt=run()
  with a.exact_session(p0,probe=True) as counts:s,dt2=run()
  for (q0,d0,g0),(q1,d1,g1)in zip(r,s):
   assert q0.tobytes()==q1.tobytes()
   for a0,b0 in ((d0,d1),(g0,g1)):
    for k in a0:
     v,u=np.asarray(a0[k]),np.asarray(b0[k]);assert v.dtype==u.dtype and v.shape==u.shape and v.tobytes()==u.tobytes(),(scenario,k,np.max(abs(v-u)))
  print(level,scenario,dt,dt2,counts,flush=True)
