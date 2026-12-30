"""Finite conditional heating/cold-contact contrasts on actual MESA crops and 2-row grids."""
from model import *
import json,hashlib
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def state_sha(a):return hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
def compact(r):
    f={k:r.pop(k) for k in ('liquid','ice','temperature','energy')}
    r['field_sha256']={k:state_sha(v)for k,v in f.items()}
    events=r.pop('events');r['event_count']=len(events);r['release_events']=[x for x in events if x['debit_kg']>0]
    r['first_release_s']=next((x['time_s']for x in events if x['debit_kg']>0),None)
    r['nonrelease_heat_J']=sum(x['heat_delivered_J']for x in events if x['debit_kg']==0)
    return f,r
def test(g,ice,powers,bank,duration,thdt,rdt,site,case_defs):
    o={};fields={};Tbase=np.full(g.shape,280.);Cbase=np.full(g.shape,10000.)
    for name,T,C,enabled,heat_bank,thermal_dt,route_dt in case_defs:
        s=ThermalRouting(g,ice,T,C);r=s.simulate(powers,heat_bank,duration_s=duration,thermal_dt_s=thermal_dt,route_dt_s=route_dt,enabled=enabled)
        f,z=compact(r);z['initial_recipient_T_K']=np.broadcast_to(np.asarray(T,float),g.shape).tolist();z['recipient_capacity_JK']=np.broadcast_to(np.asarray(C,float),g.shape).tolist();o[name]=z;fields[name]=f
        end=z['rows'][-1];print(site,name,z['seconds'],end['source_debit_kg'],end['grid_ice_kg'],end['grid_liquid_kg'],end['gross_face_water_kg'],z['max_total_residual_J'],flush=True)
    # Actual Q74 no-receiving-phase limit at same pulse timing.
    ref=q74.MeltRouting(g,np.zeros(g.shape),ice).simulate(powers,bank,duration_s=duration,thermal_dt_s=thdt,route_dt_s=rdt,mode='full')
    warm=fields['warm']['liquid'];v=ref.pop('final')*RHO
    fields['no_phase']={'liquid':v}
    cmp=dict(warm_no_phase_L1_kg=float(np.abs(warm-v).sum()),warm_no_phase_Linf_kg=float(np.abs(warm-v).max()),warm_no_phase_source_difference_kg=o['warm']['rows'][-1]['source_debit_kg']-ref['rows'][-1]['debit_kg'],warm_no_phase_final_sha256=state_sha(v),warm_no_phase_ref_time_s=ref['seconds'])
    for k in ('warm_route_fine','mixed_route_fine','mixed_thermal_fine'):
        if k in fields:
            orig='warm' if k.startswith('warm') else 'mixed'
            cmp[k+'_liquid_L1_kg']=float(np.abs(fields[k]['liquid']-fields[orig]['liquid']).sum())
            cmp[k+'_ice_L1_kg']=float(np.abs(fields[k]['ice']-fields[orig]['ice']).sum())
    return fields,o,cmp
def main():
    out={};q69.q58.native()
    # Real cropped subset around actual Q74 source cell. No actual ice map or
    # substrate C selected; demonstrator on inherited real elevations.
    for site,expected in EXPECTED.items():
        p=HERE.parent/'Q-52'/(site+'-reference.npz');assert sha(p)==expected
        with np.load(p) as x:
            row,col=(64,80) if site=='valles' else (6,12);sl=(slice(row-2,row+3),slice(col-3,col+4));z=x['z'][sl];A=x['area'][sl];dx=x['dx'][sl[0]]
            g=q48.Grid(z,A,dx,float(x['dy']));j=2*7+3;ice=q74.Ice(j,float(g.z[j])+2.,1.,50.,10000.,270.,1.)
            powers=[q74.Power(600.,1800.,5000.),q74.Power(2400.,3600.,10000.)]
            mixed=np.full(g.shape,260.);mixed.ravel()[j]=280.;Cmix=np.full(g.shape,2e6);Cmix.ravel()[j]=1e4
            cases=[('warm',280.,1e4,True,20e6,60.,.46875),('cold_high',260.,2e6,True,20e6,60.,.46875),('cold_low',260.,1e4,True,20e6,60.,.46875),('cold_medium',260.,8e5,True,20e6,60.,.46875),('mixed',mixed,Cmix,True,20e6,60.,.46875),('sealed',280.,1e4,False,20e6,60.,.46875),('off',280.,1e4,True,0.,60.,.46875),('warm_route_fine',280.,1e4,True,20e6,60.,.234375),('mixed_route_fine',mixed,Cmix,True,20e6,60.,.234375),('mixed_thermal_fine',mixed,Cmix,True,20e6,30.,.46875)]
            fields,o,cmp=test(g,ice,powers,20e6,3600.,60.,.46875,site,cases)
            fname=HERE/(site+'-phase-reference.npz');np.savez_compressed(fname,z=z,area=A,dx=dx,dy=x['dy'],**{k+'_'+v:a for k,f in fields.items()for v,a in f.items()})
            out[site]=dict(input_npz_sha256=expected,checkpoint_sha256=sha(fname),source_original_row_col=[row,col],crop_original_rows_cols=[row-2,row+3,col-3,col+4],source_cell=j,source_bed_relative_m=float(g.z[j]),source_area_m2=float(A.ravel()[j]),ice=vars(ice),powers=[vars(a)for a in powers],cases=o,comparison=cmp)
            (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
    # Heldout synthetic 2×3 bed: warm source drains toward cold downstream,
    # contrasted to entire cold substrate and finite low capacity.
    z=np.array([[.4,.15,0.],[.35,.1,.0]]);g=q48.Grid.rectangular(z);ice=q74.Ice(0,float(g.z[0])+2.,.5,2.,100.,272.,.1);powers=[q74.Power(0.,120.,10000.)]
    mixed=np.array([[280.,260.,260.],[280.,260.,260.]]);mc=np.array([[1e3,1e5,1e5],[1e3,1e5,1e5]])
    cases=[('warm',280.,1e3,True,1.2e6,10.,.3),('cold_high',260.,1e5,True,1.2e6,10.,.3),('cold_low',260.,1e3,True,1.2e6,10.,.3),('mixed',mixed,mc,True,1.2e6,10.,.3),('sealed',280.,1e3,False,1.2e6,10.,.3),('off',280.,1e3,True,0.,10.,.3),('warm_route_fine',280.,1e3,True,1.2e6,10.,.15),('mixed_route_fine',mixed,mc,True,1.2e6,10.,.15),('mixed_thermal_fine',mixed,mc,True,1.2e6,5.,.3)]
    fields,o,cmp=test(g,ice,powers,1.2e6,120.,10.,.3,'synthetic',cases)
    fname=HERE/'synthetic-phase-reference.npz';np.savez_compressed(fname,z=z,**{k+'_'+v:a for k,f in fields.items()for v,a in f.items()})
    out['synthetic']=dict(checkpoint_sha256=sha(fname),source_cell=0,source_bed_relative_m=float(g.z[0]),ice=vars(ice),powers=[vars(a)for a in powers],cases=o,comparison=cmp)
    (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
