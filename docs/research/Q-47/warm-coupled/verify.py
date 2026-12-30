"""Independent accepted-stage face and phase book audit within actual warm source."""
import experiment as e
import sys, json, numpy as np, hashlib
sys.path.insert(0,str(e.corepath.parent));core=e.load('q47_warm_verify_core',e.corepath)
p=e.P;records=[]
for kind in ('trace','liquid'):
 m=e.column.cold.Mesh(1);q,s=e.initialize(kind,m,p);A=m.area/m.area.sum();mass_cols=[0,4,5,6,7];flux_cols=[0,1,2,3,7];err=0.;je=0.;pe=0.;count=0;cells_phase=0.;maxphase=0.;dtcalls=0
 def callback(**r):
  global err,je,pe,count,cells_phase,maxphase
  dt=r['dt']
  for opening,raw,flux in ((r['old'],r['stage1_raw'],r['flux1']),(r['stage1'],r['stage2_raw'],r['flux2'])):
   F=flux[:,flux_cols];want=opening[:,mass_cols]+dt*m.accumulate(-F,F)/m.area[:,None]
   err=max(err,float(np.max(abs(want-raw[:,mass_cols])/np.maximum(1,abs(want)))))
   j0=core.j_density(opening,m,p);j1=core.j_density(raw,m,p);jwant=j0+dt*m.accumulate(-flux[:,4],flux[:,4])/m.area
   je=max(je,float(np.max(abs(j1-jwant)/np.maximum(1,abs(jwant)))))
   count+=1
  for raw,eq in ((r['stage1_raw'],r['stage1']),(r['final_raw'],r['final'])):
   pe=max(pe,float(np.max(abs(raw[:,:6]-eq[:,:6]))));delta=eq[:,6]-raw[:,6];maxphase=max(maxphase,float(np.max(abs(delta))));cells_phase+=int(np.sum(abs(delta)>1e-10))
 def horizontal(q,m,p,seconds):
  global dtcalls
  dtcalls+=1
  return core.run(q,m,p,seconds,kind='liquid',high=True,on_flux=callback)
 a,b,info=e.column.run(q,s,m,p,240,120,horizontal=horizontal,radiate=kind=='trace')
 assert err<1e-12 and je<1e-12 and pe==0 and info['J_relative']<1e-10
 if kind=='liquid':assert cells_phase>0
 records.append(dict(kind=kind,cells=m.n,horizontal_calls=dtcalls,accepted_stage_count=count,face_relative=err,Jface_relative=je,phase_unchanged_absolute=pe,phase_changed_cells=cells_phase,max_cell_vapour_phase_delta=maxphase,combined_residual=info['maxres'],combined_J_relative=info['J_relative'],final=e.diagnostics(a,b,m,p)))
print(json.dumps(dict(core_sha256=hashlib.sha256(e.corepath.read_bytes()).hexdigest(),adapter_sha256=hashlib.sha256(e.corepath.with_name('thermo_adapter.py').read_bytes()).hexdigest(),cases=records),indent=2))
