import json,hashlib,time
from pathlib import Path
from dataclasses import asdict
import numpy as np
import model as m
q=m.q;P=m.P
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def setup(dx,factor,cut,mode):
 nx=round(2/dx);ny=round(1/dx);x=(np.arange(nx)+.5)*dx;y=(np.arange(ny)+.5)*dx;X,Y=np.meshgrid(x,y);left=X<1.
 z=np.where(left,.035*np.floor(X/.5),.08+.07*(X-1.));z=np.where(left,z,z+.012*(Y-.5))
 mesh=m.Mesh.initial(z,dx,dx,factor,nx//2,cut);T=np.where(left,260.,280.);C=np.where(left,10000.,1000.)*dx*dx;V=np.full(z.shape,50*dx*dx)if mode=='air'else np.zeros(z.shape);RH=np.where(left,.85,.05)if mode=='air'else np.zeros(z.shape)
 j0=int(np.argmin((X-1.4)**2+(Y-.4)**2));i,j=np.unravel_index(j0,z.shape);cell=int(mesh.mapping[i,j]);source=m.b.Ice(cell,float(mesh.z[cell])+1.5,.25,2.,100.,272.,.1)
 return mesh,source,(int(i),int(j)),T,C,V,RH,z

def case(dx,factor,cut,mode,dt,adaptive,threshold=.02,adapt_dt=5.,retain_raw=True):
 mesh,source,source_ij,T,C,V,RH,z=setup(dx,factor,cut,mode);powers=[m.b.Power(0.,120.,10000.)];bank=1.2e6;duration=120.;thermal_dt=10.
 r=m.simulate(mesh,source,source_ij,powers,bank,duration,thermal_dt,dt,mesh.uniform(T),mesh.agg(C),0.,0.,volume=mesh.agg(V),RH=mesh.uniform(RH),adaptive=adaptive,adapt_dt=adapt_dt,threshold=threshold,retain_raw=retain_raw);f=r.pop('fields');endmesh=r.pop('mesh');r.update(dx=dx,factor=factor,cut=cut,mode=mode,dt=dt,adaptive=adaptive,threshold=threshold,adapt_dt=adapt_dt,source=asdict(source),source_ij=source_ij,bank=bank,thermal_dt=thermal_dt,duration=duration,powers=[asdict(x)for x in powers],initial_T=mesh.uniform(T).tolist(),initial_C=mesh.agg(C).tolist(),initial_Vg=mesh.agg(V).tolist(),initial_RH=mesh.uniform(RH).tolist(),initial_rect=mesh.rect.tolist(),initial_cells=len(mesh.area),initial_faces=len(mesh.edges),final_area=endmesh.area.tolist(),final_bed=endmesh.z.tolist(),final_left=endmesh.left.tolist(),final_cells=len(endmesh.area),final_faces=len(endmesh.edges),interface_width=endmesh.interface_width,field_sha={k:hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()for k,v in f.items()})
 end=r['rows'][-1];print(mode,dx,factor,cut,adaptive,threshold,adapt_dt,'cells',len(mesh.area),len(endmesh.area),'regrids',len(r['regrids']),'cross',end['cross_water_signed'],'LI',end['left_liquid'],end['left_ice'],'CPU/faces',r['CPU_s'],r['face_visits'],flush=True)
 return endmesh,f,r

def main():
 results={};arr={};raw={};cache={};specs=[]
 for mode in ('thermal','air'):
  for dx,factor,dt in ((.25,2,.6),(.125,4,.3)):
   tag='base' if dx==.25 else 'finegrid';prefix=mode+'_'+tag
   specs.extend([(prefix+'_fine',dx,1,False,mode,dt,False),(prefix+'_coarse',dx,factor,False,mode,dt,False),(prefix+'_adaptive',dx,factor,False,mode,dt,True)])
  specs.extend([(mode+'_threshold',.25,2,False,mode,.6,True,.2),(mode+'_cadence_fine',.25,1,False,mode,.6,False,.02,2.5),(mode+'_cadence',.25,2,False,mode,.6,True,.02,2.5),(mode+'_cut',.25,2,True,mode,.6,True)])
 for name,*args in specs:
  mesh,f,r=case(*args);rr=r.pop('remap_raw');
  for i,v in enumerate(rr):raw.update({f'{name}_{i}_'+k:a for k,a in v.items()})
  cache[name]=(mesh,f);results[name]=r;arr.update({name+'_'+k:v for k,v in f.items()});arr[name+'_mapping']=mesh.mapping;arr[name+'_rect']=mesh.rect;arr[name+'_edges']=np.array(mesh.edges,float)
  if name.endswith('_coarse')or name.endswith('_adaptive')or name.endswith('_threshold')or name.endswith('_cadence'):
   fine=name.rsplit('_',1)[0]+'_fine'if name.endswith(('_coarse','_adaptive'))else mode+'_base_fine'
   if name.endswith('_threshold'):fine=name.split('_')[0]+'_base_fine'
   if name.endswith('_cadence'):fine=name+'_fine'
   fm,ff=cache[fine];r['expanded_fine_L1']={k:float(np.abs(mesh.expand(f[k])-fm.expand(ff[k])).sum())for k in('W','L','I','V','E')};r['phase_map_L1']=sum(r['expanded_fine_L1'][k]for k in('L','I','V'));r['fine_face_visit_ratio']=r['face_visits']/results[fine]['face_visits'];r['fine_phase_call_ratio']=r['phase_calls']/results[fine]['phase_calls'];r['fine_CPU_ratio']=r['CPU_s']/results[fine]['CPU_s']
 path=Path('reference.npz');np.savez_compressed(path,**arr);assert path.stat().st_size<800000
 rawpath=Path('remap-reference.npz');np.savez_compressed(rawpath,**raw);assert rawpath.stat().st_size<800000
 inputs={f:sha(P/f)for f in('Q-94/composite/model.py','Q-80/model.py','Q-86/model.py','Q-74/model.py','Q-58/kernel.cpp')};Path('results.json').write_text(json.dumps(dict(inputs=inputs,checkpoint_sha=sha(path),remap_checkpoint_sha=sha(rawpath),cases=results),separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
