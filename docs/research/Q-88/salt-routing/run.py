import json,hashlib,time
from pathlib import Path
from dataclasses import asdict
import numpy as np
import model as m
q=m.q;b=m.b;P=m.P
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
ctx=json.loads((P/'Q-49/context/snapshot.json').read_text())
def ratio(site):
 c=next(r for r in ctx['rows'] if r['siteId']==site);return c['saltDissolvedKgM2']/c['waterLiquidKgM2']
def runsite(site):
 if site=='synthetic':
  grid=q.q48.Grid.rectangular(np.array([[.4,.15,0.],[.35,.1,0.]]),.3,.3);j=0;source=b.Ice(j,float(grid.z[j])+2.,.5,2.,100.,272.,.1);powers=[b.Power(0.,120.,10000.)];duration=120.;bank=1.2e6;th=10.;dt=1.5;C=np.full(grid.shape,1e5);pre=.4;source_hash=None
 else:
  pp=P/'Q-52'/f'{site}-reference.npz';source_hash=sha(pp)
  with np.load(pp) as f:
   i,j0=(64,80) if site=='valles' else (6,12);sl=(slice(i-1,i+2),slice(j0-1,j0+2));grid=q.q48.Grid(f['z'][sl],f['area'][sl],f['dx'][sl[0]],float(f['dy']))
  j=4;source=b.Ice(j,float(grid.z[j])+2.,1.,50.,10000.,270.,1.);powers=[b.Power(600.,1800.,5000.),b.Power(2400.,3600.,10000.)];duration=3600.;bank=20e6;th=60.;dt=60.;C=np.full(grid.shape,2e6);pre=1.
 W=np.zeros(grid.shape);W.ravel()[j]=pre;S=W*ratio('valles' if site=='synthetic' else site);cold=np.full(grid.shape,260.);warm=np.full(grid.shape,280.)
 defs=[('pure_cold',np.zeros_like(S),cold,dt,True,0.),('salted_cold',S,cold,dt,True,0.),('salted_cold_fine',S,cold,dt/2,True,0.),('salted_warm',S,warm,dt,True,0.),('salted_cut',S,cold,dt,False,0.),('pure_warm',np.zeros_like(S),warm,dt,True,0.)]
 if site=='synthetic':
  defs.extend([('salted_enthalpy_sensitivity',S,cold,dt,True,20000.),('salted_below_eutectic',S,np.full(grid.shape,245.),dt,False,0.),('salted_weak_capacity',S,cold,dt,True,0.),('salted_thaw',S,np.full(grid.shape,245.),dt,True,0.),('salted_thaw_Hs',S,np.full(grid.shape,245.),dt,True,20000.)])
 out={};fields={}
 for name,s,T,step,enabled,Hs in defs:
  cap=C if name not in ('salted_weak_capacity','salted_thaw','salted_thaw_Hs') else np.full(grid.shape,1000.)
  r=m.Routing(grid,source,W,s,T,cap,Hs=Hs).simulate(powers,bank,duration,th,step,enabled)
  f=r.pop('fields');r.update(initial_W=W.tolist(),initial_S=s.tolist(),initial_T=T.tolist(),capacity=cap.tolist(),dt=step,enabled=enabled,Hs=Hs,field_sha={k:hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()for k,v in f.items()})
  mask=np.arange(grid.area.size)!=j;r['outside_source_W']=float(f['W'].ravel()[mask].sum());r['outside_source_S']=float(f['S'].ravel()[mask].sum());r['phase_outside_source_S']=float(f['dissolved_salt'].ravel()[mask].sum());out[name]=r;fields.update({name+'_'+k:v for k,v in f.items()});print(site,name,r['outside_source_W'],r['outside_source_S'],r['rows'][-1]['phases'],r['max_error'],flush=True)
 # exact pure-water Q80 same stocks and source; no new reference geometry.
 for name,T in [('pure_cold',cold),('pure_warm',warm)]:
  ref=q.ThermalRouting(grid,source,T,C,initial_ice=W if name=='pure_cold' else None,initial_liquid=W if name=='pure_warm' else None).simulate(powers,bank,duration_s=duration,thermal_dt_s=th,route_dt_s=dt,record=4)
  out[name]['Q80_reference_liquid_L1_kg']=float(np.abs(fields[name+'_liquid_water']-ref['liquid']).sum());out[name]['Q80_reference_ice_L1_kg']=float(np.abs(fields[name+'_ice']-ref['ice']).sum())
 path=Path(site+'-reference.npz');np.savez_compressed(path,z=grid.z.reshape(grid.shape),area=grid.area.reshape(grid.shape),dx=grid.dx,dy=grid.dy,**fields)
 return dict(site=site,source_input_SHA=source_hash,checkpoint_SHA=sha(path),site_salt_ratio=ratio('valles' if site=='synthetic' else site),source=asdict(source),powers=[asdict(x)for x in powers],duration=duration,thermal_dt=th,bank=bank,cases=out)
def main():
 results={};inputs={f:sha(P/f)for f in ('Q-80/model.py','Q-46/cold-salt/model.py','Q-74/model.py','Q-49/context/snapshot.json','Q-58/kernel.cpp')}
 for site in ('synthetic','valles','hellas'):
  results[site]=runsite(site);Path('results.json').write_text(json.dumps(dict(inputs=inputs,sites=results),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
