import json,hashlib,time
from pathlib import Path
from dataclasses import asdict
import numpy as np
import model as m
q=m.q;P=m.P
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def setup(dx,factor,cut,mode):
 nx=round(2/dx);ny=round(1/dx);x=(np.arange(nx)+.5)*dx;y=(np.arange(ny)+.5)*dx;X,Y=np.meshgrid(x,y);left=X<1.
 # Physical bed piecewise .5m plateaus on left, same underlying geometry in all refinements.
 z=np.where(left,.035*np.floor(X/.5),.08+.07*(X-1.));z=np.where(left,z,z+.012*(Y-.5))
 mesh=m.Mesh(z,dx,dx,factor,nx//2,cut);T=np.where(left,260.,280.);C=np.where(left,10000.,1000.)*dx*dx;V=np.full(z.shape,50*dx*dx) if mode=='air' else np.zeros(z.shape);RH=np.where(left,.85,.05) if mode=='air' else np.zeros(z.shape)
 # Point-source receiver on fine side, shared index within each matched fine/composite resolution.
 j0=int(np.argmin((X-1.4)**2+(Y-.4)**2));i,j=np.unravel_index(j0,z.shape);cell=int(mesh.mapping[i,j]);source=m.b.Ice(cell,float(mesh.z[cell])+1.5,.25,2.,100.,272.,.1)
 powers=[m.b.Power(0.,120.,10000.)];bank=1.2e6;duration=120.;thermal_dt=10.
 return mesh,source,powers,bank,duration,thermal_dt,T,C,V,RH,z,(i,j)
def case(dx,factor,cut,mode,dt):
 mesh,source,powers,bank,dur,th,T,C,V,RH,z,source_ij=setup(dx,factor,cut,mode)
 r=m.simulate(mesh,source,powers,bank,dur,th,dt,mesh.uniform(T),mesh.aggregate(C),0.,0.,volume=mesh.aggregate(V),RH=mesh.uniform(RH));f=r.pop('fields');r.update(dx=dx,factor=factor,cut=cut,mode=mode,dt=dt,source=asdict(source),source_ij=list(map(int,source_ij)),bank=bank,thermal_dt=th,duration=dur,powers=[asdict(x)for x in powers],initial_T=mesh.uniform(T).tolist(),capacity=mesh.aggregate(C).tolist(),gas_volume=mesh.aggregate(V).tolist(),initial_RH=mesh.uniform(RH).tolist(),area=mesh.area.tolist(),bed=mesh.z.tolist(),left=mesh.left.tolist(),cells=len(mesh.area),faces=len(mesh.edges),colors=len(mesh.colors),interface_width=mesh.interface_width,field_sha={k:hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()for k,v in f.items()})
 # Actual regular Q80/Q86 path with identical source/forcing for monolithic controls.
 if factor==1 and not cut and dx==.25 and dt==.6:
  grid=q.q48.Grid.rectangular(z,dx,dx);s=m.b.Ice(int(np.ravel_multi_index(source_ij,z.shape)),source.bed_m,source.area_m2,source.mass_kg,source.capacity_JK,source.initial_K,source.threshold_kg)
  if mode=='air':ref=q.AirRouting(grid,s,T,C,V,15000.,RH).simulate(powers,bank,duration_s=dur,thermal_dt_s=th,route_dt_s=dt,record=4)
  else:ref=q.q80.ThermalRouting(grid,s,T,C).simulate(powers,bank,duration_s=dur,thermal_dt_s=th,route_dt_s=dt,record=4)
  r['actual_reference_L1']={k:float(np.abs(f[k]-ref[name].ravel()).sum())for k,name in [('L','liquid'),('I','ice'),('T','temperature'),('E','energy')]}
  if mode=='air':r['actual_reference_L1']['V']=float(np.abs(f['V']-ref['vapor'].ravel()).sum())
 end=r['rows'][-1];print(mode,dx,factor,cut,dt,'cross',end['cross_water_signed'],'LI',end['left_liquid'],end['left_ice'],'E',r['max_error'],flush=True)
 return mesh,f,r
def main():
 results={};arr={};cache={}
 specs=[]
 for mode in ('thermal','air'):
  specs.extend([(f'{mode}_fine',.25,1,False,mode,.6),(f'{mode}_composite',.25,2,False,mode,.6),(f'{mode}_fine_dt',.25,1,False,mode,.3),(f'{mode}_composite_dt',.25,2,False,mode,.3),(f'{mode}_cut',.25,2,True,mode,.6),(f'{mode}_fine_grid',.125,1,False,mode,.3),(f'{mode}_composite_grid',.125,4,False,mode,.3)])
 for name,*args in specs:
  mesh,f,r=case(*args);cache[name]=(mesh,f);results[name]=r;arr.update({name+'_'+k:v for k,v in f.items()});arr[name+'_mapping']=mesh.mapping;arr[name+'_rect']=mesh.rect;arr[name+'_edges']=np.array(mesh.edges,float)
  if name.endswith('_composite') or name.endswith('_composite_dt') or name.endswith('_composite_grid'):
   fine=name.replace('_composite','_fine');fm,ff=cache[fine];r['restricted_fine_L1']={k:float(np.abs(f[k]-mesh.aggregate(ff[k].reshape(mesh.base_shape))).sum())for k in ('W','L','I','V','E')}
  if name.endswith('_grid'):
   # Restrict both resolutions to identical .5m square observation bins; same physical extent, different source receiver discretization.
   prev=name[:-5]+'_dt';pm,pf=cache[prev]
   def obs(M,F,k):
    # distribute composite mass uniformly over its own constituent fine cells for diagnostic only
    count=np.bincount(M.mapping.ravel());base=(F[k]/count)[M.mapping];f=round(.5/M.dx);ny,nx=M.base_shape;return base.reshape(ny//f,f,nx//f,f).sum((1,3))
   r['common_halfmeter_L1']={k:float(np.abs(obs(mesh,f,k)-obs(pm,pf,k)).sum())for k in ('W','L','I','V','E')}
 path=Path('reference.npz');np.savez_compressed(path,**arr);assert path.stat().st_size<800000
 inputs={f:sha(P/f)for f in ('Q-80/model.py','Q-86/model.py','Q-74/model.py','Q-58/kernel.cpp')};Path('results.json').write_text(json.dumps(dict(inputs=inputs,checkpoint_sha=sha(path),cases=results),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
