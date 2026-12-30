"""Finite conditional saline/air stand, actual Q88 geometry and pure Q86 limits."""
from model import *
import json,hashlib,time
from dataclasses import asdict
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def state_sha(a):return hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
ctx=json.loads((HERE.parent/'Q-49/context/snapshot.json').read_text())
def ratio(site):
 c=next(r for r in ctx['rows']if r['siteId']==site);return c['saltDissolvedKgM2']/c['waterLiquidKgM2']
def runsite(site):
 if site=='synthetic':
  grid=q88.q.q48.Grid.rectangular(np.array([[.4,.15,0.],[.35,.1,0.]]),.3,.3);j=0;source=b.Ice(j,float(grid.z[j])+2.,.5,2.,100.,272.,.1);powers=[b.Power(0.,120.,10000.)];duration=120.;bank=1.2e6;th=10.;dt=1.5;Cwarm=1e5;Ccold=1e5;pre=.4;volume=5.;source_hash=None
 else:
  pp=HERE.parent/'Q-52'/(site+'-reference.npz');source_hash=sha(pp);assert source_hash==EXPECTED[site]
  with np.load(pp)as f:
   i,k=(64,80)if site=='valles'else(6,12);sl=(slice(i-1,i+2),slice(k-1,k+2));grid=q88.q.q48.Grid(f['z'][sl],f['area'][sl],f['dx'][sl[0]],float(f['dy']))
  j=4;source=b.Ice(j,float(grid.z[j])+2.,1.,50.,10000.,270.,1.);powers=[b.Power(600.,1800.,5000.),b.Power(2400.,3600.,10000.)];duration=3600.;bank=20e6;th=60.;dt=60.;Cwarm=1e6;Ccold=2e6;pre=1.;volume=10.
 W=np.full(grid.shape,pre);S=np.zeros(grid.shape);S.ravel()[j]=pre*ratio('valles'if site=='synthetic'else site)
 isolated=np.zeros(grid.shape);isolated.ravel()[j]=pre
 # Uniform prewetting is a finite artificial solvent-contact control; only source
 # has salt, inherited ratio; no real map. Isolated-front test deliberately
 # retains only source prewater and catches unsupported dilute-vapor branch.
 defs=[
 ('pure_warm',W,np.zeros_like(S),280.,Cwarm,volume,.05,True,True,dt),
 ('salted_warm_dry',W,S,280.,Cwarm,volume,.05,True,True,dt),
 ('salted_warm_near_sat',W,S,280.,Cwarm,volume,.99,True,True,dt),
 ('salted_warm_sealed_air',W,S,280.,Cwarm,volume,.05,False,True,dt),
 ('salted_warm_fine',W,S,280.,Cwarm,volume,.05,True,True,dt/2),
 ('salted_warm_source_off',W,S,280.,Cwarm,volume,.05,True,False,dt),
 ('salted_cold_reject',W,S,260.,Ccold,volume,.05,True,True,dt),
 ('salted_cold_sealed_air',W,S,260.,Ccold,volume,.05,False,True,dt),
 ('salted_isolated_dry_front',isolated,S,280.,Cwarm,volume,.05,True,True,dt)]
 if site=='synthetic':
  defs.extend([('salted_hydrate_sealed',isolated,S,245.,Ccold,volume,.05,False,False,dt),('salted_hydrate_reject',isolated,S,245.,Ccold,volume,.05,True,False,dt),('salted_concentrated_reject',W,S*40.,280.,Cwarm,volume,.05,True,False,dt)])
 out={};fields={}
 for name,w,s,T,C,V,RH,access,enabled,step in defs:
  meta=dict(initial_W=w.tolist(),initial_S=s.tolist(),T_K=T,C_JK=C,gas_volume_m3=V,initial_RH=RH,access=access,enabled=enabled,dt=step)
  try:
   r=Routing(grid,source,w,s,T,C,V,15000.,RH,access).simulate(powers,bank,duration,th,step,enabled)
  except (Unsupported,ValueError) as e:
   # Only explicit supported-domain rejection counts as diagnostic; unexpected
   # numerical or energy/ledger failures propagate.
   msg=str(e)
   if not isinstance(e,Unsupported) and not any(x in msg for x in ('warm dilute branch only','warm phase','outside phase energy','Q51 bracket')):raise
   out[name]=dict(status='rejected',reason=msg,**meta);print(site,name,'rejected',msg,flush=True);continue
  f=r.pop('fields');r.update(meta,status='accepted',field_sha={k:state_sha(v)for k,v in f.items()})
  mask=np.arange(grid.area.size)!=j;r['outside_source_S']=float(f['S'].ravel()[mask].sum());r['outside_source_condensed_W']=float((f['W']-f['vapor']).ravel()[mask].sum())
  events=r.pop('events');r['event_count']=len(events);r['release_events']=[e for e in events if e['debit_kg']>0];r['nonrelease_heat_J']=sum(e['heat']for e in events if e['debit_kg']==0)
  out[name]=r;fields.update({name+'_'+k:v for k,v in f.items()});end=r['rows'][-1];print(site,name,end['phases'],end['vapor_net'],end['gross_S'],end['gross_W'],r['max_error'],flush=True)
 # Actual Q86 pure-water comparator, same prewet finite mass and source/air.
 # Different imported dataclass identity: reconstruct source/power exactly.
 refsource=q86.q74.Ice(**asdict(source));refpowers=[q86.q74.Power(**asdict(a))for a in powers]
 ref=q86.AirRouting(grid,refsource,280.,Cwarm,volume,15000.,.05,initial_liquid=W).simulate(refpowers,bank,duration_s=duration,thermal_dt_s=th,route_dt_s=dt,record=4)
 pure=out['pure_warm'];pure['Q86_liquid_L1_kg']=float(np.abs(fields['pure_warm_liquid_water']-ref['liquid']).sum());pure['Q86_ice_L1_kg']=float(np.abs(fields['pure_warm_ice']-ref['ice']).sum());pure['Q86_vapor_L1_kg']=float(np.abs(fields['pure_warm_vapor']-ref['vapor']).sum());pure['Q86_temperature_Linf_K']=float(np.abs(fields['pure_warm_t']+TM-ref['temperature']).max())
 npz=HERE/(site+'-reference.npz');np.savez_compressed(npz,z=grid.z.reshape(grid.shape),area=grid.area.reshape(grid.shape),dx=grid.dx,dy=grid.dy,**fields)
 return dict(source_input_SHA=source_hash,checkpoint_SHA=sha(npz),source=asdict(source),powers=[asdict(a)for a in powers],duration=duration,thermal_dt=th,bank=bank,source_cell=j,site_salt_ratio=ratio('valles'if site=='synthetic'else site),cases=out)
def main():
 inputs={f:sha(HERE.parent/f)for f in ('Q-88/salt-routing/model.py','Q-86/model.py','Q-63/warm-residue-path/model.py','Q-80/model.py','Q-49/context/snapshot.json','Q-58/kernel.cpp')}
 out={}
 for site in ('synthetic','valles','hellas'):
  out[site]=runsite(site);(HERE/'results.json').write_text(json.dumps(dict(inputs=inputs,sites=out),separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
