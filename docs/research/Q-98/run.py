"""Actual Q92 finite terrain/synthetic stand: cold coexistence alternative."""
from model import *
import hashlib,json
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
 defs=[
 ('pure_cold',W,np.zeros_like(S),260.,Ccold,volume,.05,True,True,dt),
 ('salted_cold_dry',W,S,260.,Ccold,volume,.05,True,True,dt),
 ('salted_cold_near_sat',W,S,260.,Ccold,volume,.99,True,True,dt),
 ('salted_cold_sealed_air',W,S,260.,Ccold,volume,.05,False,True,dt),
 ('salted_cold_fine',W,S,260.,Ccold,volume,.05,True,True,dt/2),
 ('salted_cold_source_off',W,S,260.,Ccold,volume,.05,True,False,dt),
 ('salted_warm_regression',W,S,280.,Cwarm,volume,.05,True,True,dt)]
 if site=='synthetic':
  defs.extend([('salted_hydrate_reject',isolated,S,245.,Ccold,volume,.05,True,False,dt),('salted_hydrate_sealed',isolated,S,245.,Ccold,volume,.05,False,False,dt),('salted_single_cold_brine_reject',W,S*12.,270.,Ccold,volume,.05,True,False,dt),('salted_dry_reject',np.zeros_like(W),S,260.,Ccold,volume,.05,True,False,dt),('salted_near_melt',W,S,270.,Ccold,volume,.05,True,True,dt),('salted_isolated_cold',isolated,S,260.,Ccold,volume,.05,True,True,dt)])
 out={};fields={}
 for name,w,s,T,C,V,RH,access,enabled,step in defs:
  meta=dict(initial_W=w.tolist(),initial_S=s.tolist(),T_K=T,C_JK=C,gas_volume_m3=V,initial_RH=RH,access=access,enabled=enabled,dt=step)
  try:
   r=Routing(grid,source,w,s,T,C,V,15000.,RH,access).simulate(powers,bank,duration,th,step,enabled)
  except Unsupported as e:
   out[name]=dict(status='rejected',reason=str(e),**meta);print(site,name,'rejected',str(e),flush=True);continue
  f=r.pop('fields');r.update(meta,status='accepted',field_sha={k:state_sha(v)for k,v in f.items()})
  mask=np.arange(grid.area.size)!=j;r['outside_source_S']=float(f['S'].ravel()[mask].sum());r['outside_source_condensed_W']=float((f['W']-f['vapor']).ravel()[mask].sum());event=r.pop('events');r['event_count']=len(event);r['release_events']=[e for e in event if e['debit_kg']>0];r['nonrelease_heat_J']=sum(e['heat']for e in event if e['debit_kg']==0)
  # Final cold coexistence activity only where actual positive ice+brine states.
  aw=[];sres=[]
  for idx in np.ndindex(grid.shape):
   if f['S'][idx]>0 and f['ice'][idx]>0 and f['liquid_water'][idx]>0 and access:
    TT=float(f['t'][idx]+TM);p=q88.salt.Phases(*(float(f[k][idx])for k in ('liquid_water','dissolved_salt','ice','hh_salt','hh_water','halite')))
    a=coexist_aw(TT,p);aw.append(a);sres.append(abs(float(f['vapor'][idx])*RV*TT/V-a*supercooled(TT)))
  r['final_cold_aw_bounds']=[min(aw),max(aw)]if aw else None;r['final_cold_sat_residual_Pa']=max(sres,default=0.)
  out[name]=r;fields.update({name+'_'+k:v for k,v in f.items()});end=r['rows'][-1];print(site,name,end['phases'],end['vapor_net'],end['gross_S'],end['gross_W'],r['phase_calls'],r['max_error'],flush=True)
 # Matching actual Q86 pure cold comparator and actual Q92 warm/sealed archived
 # controls with unchanged access branch.
 refsource=q86.q74.Ice(**asdict(source));refpowers=[q86.q74.Power(**asdict(a))for a in powers]
 ref=q86.AirRouting(grid,refsource,260.,Ccold,volume,15000.,.05,initial_ice=W).simulate(refpowers,bank,duration_s=duration,thermal_dt_s=th,route_dt_s=dt,record=4)
 r=out['pure_cold'];r['Q86_liquid_L1_kg']=float(np.abs(fields['pure_cold_liquid_water']-ref['liquid']).sum());r['Q86_ice_L1_kg']=float(np.abs(fields['pure_cold_ice']-ref['ice']).sum());r['Q86_vapor_L1_kg']=float(np.abs(fields['pure_cold_vapor']-ref['vapor']).sum())
 with np.load(HERE.parent/'Q-92'/(site+'-reference.npz'))as old:
  for a,k in [('salted_warm_regression','salted_warm_dry'),('salted_cold_sealed_air','salted_cold_sealed_air')]:
   out[a]['Q92_reference_L1']={n:float(np.abs(fields[a+'_'+n]-old[k+'_'+n]).sum())for n in ('liquid_water','dissolved_salt','ice','hh_water','hh_salt','halite','vapor','t','E')}
 npz=HERE/(site+'-reference.npz');np.savez_compressed(npz,z=grid.z.reshape(grid.shape),area=grid.area.reshape(grid.shape),dx=grid.dx,dy=grid.dy,**fields)
 return dict(source_input_SHA=source_hash,checkpoint_SHA=sha(npz),source=asdict(source),powers=[asdict(a)for a in powers],duration=duration,thermal_dt=th,bank=bank,source_cell=j,site_salt_ratio=ratio('valles'if site=='synthetic'else site),cases=out)
def main():
 inputs={f:sha(HERE.parent/f)for f in ('Q-92/model.py','Q-88/salt-routing/model.py','Q-86/model.py','Q-46/cold-salt/model.py','Q-45/thermo/thermo.py','Q-49/context/snapshot.json','Q-58/kernel.cpp')}
 # Actual Q50 moderate cold water activity comparison, not adopted as closure.
 q50=load('q98_q50',HERE.parent/'Q-50/vapor-pore/model.py');comparison=[]
 for t in (-1.,-2.,-5.,-8.,-10.):
  T=TM+t;xi=q88.salt.ice_x(t);mol=xi/(1.-xi)/MW;p=q88.salt.Phases(1.,mol*MW,1.,0.,0.,0.);a=coexist_aw(T,p)
  if .0<=mol<=3. and -10<=T-273.15<=0:comparison.append(dict(T_K=T,molality=mol,ice_activity=a,Q50_activity=q50.activity(T-273.15,mol),relative_error=a/q50.activity(T-273.15,mol)-1))
 out={}
 for site in ('synthetic','valles','hellas'):
  out[site]=runsite(site);(HERE/'results.json').write_text(json.dumps(dict(inputs=inputs,Q50_overlap=comparison,sites=out),separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
