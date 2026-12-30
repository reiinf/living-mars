"""Actual finite Q80 geometry subset and pure-water atmosphere controls."""
from model import *
import json,hashlib
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def state_sha(a):return hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
def compact(r):
    f={k:r.pop(k)for k in ('liquid','ice','vapor','temperature','energy')};r['field_sha256']={k:state_sha(v)for k,v in f.items()}
    e=r.pop('events');r['event_count']=len(e);r['release_events']=[x for x in e if x['debit_kg']>0];r['first_release_s']=next((x['time_s']for x in e if x['debit_kg']>0),None)
    r['nonrelease_heat_J']=sum(x['heat_delivered_J']for x in e if x['debit_kg']==0)
    return f,r
def test(g,ice,powers,duration,site,case_defs):
    o={};fields={}
    for name,T,C,V,RH,access,enabled,bank,thdt,rdt in case_defs:
        s=AirRouting(g,ice,T,C,V,15000.,RH,access=access)
        r=s.simulate(powers,bank,duration_s=duration,thermal_dt_s=thdt,route_dt_s=rdt,enabled=enabled);f,z=compact(r);o[name]=z;fields[name]=f
        z['initial_T_K']=np.broadcast_to(np.asarray(T,float),g.shape).tolist();z['capacity_JK']=np.broadcast_to(np.asarray(C,float),g.shape).tolist();z['gas_volume_m3']=np.broadcast_to(np.asarray(V,float),g.shape).tolist();z['initial_RH']=np.broadcast_to(np.asarray(RH,float),g.shape).tolist();z['initial_dry_pressure_Pa']=15000.;z['access']=access;z['enabled']=enabled;z['bank_J']=bank;z['thermal_dt_s']=thdt;z['route_dt_s']=rdt
        end=z['rows'][-1];print(site,name,z['seconds'],end['source_debit_kg'],end['grid_ice_kg'],end['grid_liquid_kg'],end['vapor_net_kg'],end['gross_face_water_kg'],z['max_total_residual_J'],flush=True)
    ref=q80.ThermalRouting(g,ice,280.,1e4 if site!='synthetic' else 1e3).simulate(powers,20e6 if site!='synthetic' else 1.2e6,duration_s=duration,thermal_dt_s=60. if site!='synthetic' else 10.,route_dt_s=.46875 if site!='synthetic' else .3)
    cmp={'actual_Q80_no_air_liquid_L1_kg':float(np.abs(fields['no_air']['liquid']-ref['liquid']).sum()),'actual_Q80_no_air_ice_L1_kg':float(np.abs(fields['no_air']['ice']-ref['ice']).sum())}
    fields['Q80_reference']={'liquid':ref['liquid'],'ice':ref['ice']}
    for k in ('dry_fine','dry_thermal_fine'):
        if k in fields:
            for prop in ('ice','liquid','vapor'):cmp[k+'_'+prop+'_L1_kg']=float(np.abs(fields[k][prop]-fields['warm_dry'][prop]).sum())
    return fields,o,cmp
def main():
    out={};q69.q58.native()
    for site,expected in EXPECTED.items():
        p=HERE.parent/'Q-52'/(site+'-reference.npz');assert sha(p)==expected
        with np.load(p)as x:
            row,col=(64,80)if site=='valles'else(6,12);sl=(slice(row-1,row+2),slice(col-1,col+2));z=x['z'][sl];A=x['area'][sl];dx=x['dx'][sl[0]]
            g=q48.Grid(z,A,dx,float(x['dy']));j=4;ice=q74.Ice(j,float(g.z[j])+2.,1.,50.,10000.,270.,1.)
            powers=[q74.Power(600.,1800.,5000.),q74.Power(2400.,3600.,10000.)]
            cases=[('no_air',280.,1e4,0.,0.,False,True,20e6,60.,.46875),('warm_dry',280.,1e4,500.,.05,True,True,20e6,60.,.46875),('near_sat',280.,1e4,500.,.99,True,True,20e6,60.,.46875),('air_sealed',280.,1e4,500.,.05,False,True,20e6,60.,.46875),('cold_dry',260.,2e6,500.,.05,True,True,20e6,60.,.46875),('cold_near_sat',260.,2e6,500.,.99,True,True,20e6,60.,.46875),('source_off',280.,1e4,500.,.05,True,False,20e6,60.,.46875),('dry_fine',280.,1e4,500.,.05,True,True,20e6,60.,.234375),('dry_thermal_fine',280.,1e4,500.,.05,True,True,20e6,30.,.46875)]
            f,o,cmp=test(g,ice,powers,3600.,site,cases)
            fname=HERE/(site+'-air-reference.npz');np.savez_compressed(fname,z=z,area=A,dx=dx,dy=x['dy'],**{k+'_'+v:a for k,r in f.items()for v,a in r.items()})
            out[site]=dict(input_npz_sha256=expected,checkpoint_sha256=sha(fname),source_original_row_col=[row,col],crop_original_rows_cols=[row-1,row+2,col-1,col+2],source_cell=j,ice=vars(ice),powers=[vars(a)for a in powers],cases=o,comparison=cmp)
            (HERE/'results.json').write_text(json.dumps(out,separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
    g=q48.Grid.rectangular(np.array([[.4,.15,0.],[.35,.1,.0]]));ice=q74.Ice(0,float(g.z[0])+2.,.5,2.,100.,272.,.1);powers=[q74.Power(0.,120.,10000.)]
    cases=[('no_air',280.,1e3,0.,0.,False,True,1.2e6,10.,.3),('warm_dry',280.,1e3,50.,.05,True,True,1.2e6,10.,.3),('near_sat',280.,1e3,50.,.99,True,True,1.2e6,10.,.3),('air_sealed',280.,1e3,50.,.05,False,True,1.2e6,10.,.3),('cold_dry',260.,1e5,50.,.05,True,True,1.2e6,10.,.3),('cold_near_sat',260.,1e5,50.,.99,True,True,1.2e6,10.,.3),('source_off',280.,1e3,50.,.05,True,False,1.2e6,10.,.3),('dry_fine',280.,1e3,50.,.05,True,True,1.2e6,10.,.15),('dry_thermal_fine',280.,1e3,50.,.05,True,True,1.2e6,5.,.3)]
    f,o,cmp=test(g,ice,powers,120.,'synthetic',cases)
    # Independent clean sublimation (initial ice only, no source or heat).
    g2=q48.Grid.rectangular(np.array([[0.]]));src=q74.Ice(0,0.,1.,0.,100.,260.);ss=AirRouting(g2,src,260.,10000.,50.,15000.,.05,initial_ice=2.)
    rr=ss.simulate([],0.,duration_s=1.,thermal_dt_s=.5,route_dt_s=.2,enabled=False);a,r=compact(rr);o['ice_only_sublimation_control']=r;f['ice_only_sublimation_control']=a
    # Finite initial supersaturated vapor deposits/melts at local equilibrium,
    # no external water or source. Warm and cold pure vapor controls.
    for T,name in ((280.,'warm_supersaturated'),(260.,'cold_supersaturated')):
        ss=AirRouting(g2,src,T,10000.,50.,15000.,1.1);a,r=compact(ss.simulate([],0.,duration_s=1.,thermal_dt_s=.5,route_dt_s=.2,enabled=False));o[name]=r;f[name]=a
    fname=HERE/'synthetic-air-reference.npz';np.savez_compressed(fname,z=g.z.reshape(g.shape),**{k+'_'+v:a for k,r in f.items()for v,a in r.items()})
    out['synthetic']=dict(checkpoint_sha256=sha(fname),source_cell=0,ice=vars(ice),powers=[vars(a)for a in powers],cases=o,comparison=cmp)
    (HERE/'results.json').write_text(json.dumps(out,separators=(',',':'),sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
