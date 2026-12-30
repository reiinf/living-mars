"""Actual MESA crops, small isolated ice patch, closed route with no assumed wet geography."""
from model import *
import hashlib,json
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def state_sha(a):return hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
def pick(g,v,mask):
    # Same deterministic actual bed selection as Q69, NOT actual ice map.
    z=g.z.reshape(g.shape);H=q52.maxwet(g,v);inner=np.zeros(g.shape,bool);inner[1:-1,1:-1]=True
    lower=np.zeros(g.shape,bool);lower[1:-1,1:-1]=z[1:-1,1:-1]>np.minimum.reduce([z[:-2,1:-1],z[2:,1:-1],z[1:-1,:-2],z[1:-1,2:]])
    c=np.flatnonzero(inner&lower&(z>H+5)&(z<H+15)&(v==0)&~mask)
    return int(c[len(c)//2]),len(c)
def compact(r):
    a=r.pop('final');r['final_sha256']=state_sha(a)
    events=r.pop('events')
    # Preserve complete per-release records, summarize zero events without huge archive.
    r['thermal_event_count']=len(events);r['release_events']=[x for x in events if x['debit_kg']>0]
    r['status_counts']={k:sum(x['status']==k for x in events) for k in sorted({x['status'] for x in events})}
    r['first_release_s']=next((x['time_s']for x in events if x['debit_kg']>0),None)
    r['nonrelease_heat_requested_J']=sum(x['heat_requested_J']for x in events if x['debit_kg']==0)
    r['nonrelease_heat_delivered_J']=sum(x['heat_delivered_J']for x in events if x['debit_kg']==0)
    return a,r
def main():
    out={};q69.q58.native()
    powers=[Power(600.,1800.,5000.),Power(2400.,3600.,10000.)]
    for site,h in EXPECTED.items():
        p=HERE.parent/'Q-52'/(site+'-reference.npz');assert sha(p)==h
        with np.load(p) as x:
            g=q48.Grid(x['z'],x['area'],x['dx'],float(x['dy']));j,n=pick(g,x['initial'],x['mask'])
            ice=Ice(j,float(g.z[j])+2.,1.,50.,10000.,270.,1.)
            # Start dry grid: not actual IX, isolate finite source signal and
            # avoid hiding in huge background Q52 conditional water stocks.
            s=MeltRouting(g,np.zeros(g.shape),ice);cases={};fields={}
            for name,bank,enabled,mode,thdt in [
                ('zero',0.,True,'dynamic',60.),('insufficient',200000.,True,'dynamic',60.),
                ('partial',6e6,True,'dynamic',60.),('excess',20e6,True,'dynamic',60.),
                ('excess_full',20e6,True,'full',60.),('excess_refined',20e6,True,'dynamic',30.),
                ('excess_thermal_fine',20e6,True,'dynamic',15.),('excess_route_refined',20e6,True,'dynamic',60.),('excess_sealed',20e6,False,'dynamic',60.),('excess_static_negative',20e6,True,'static-negative-control',60.)]:
                z=s.simulate(powers,bank,enabled=enabled,mode=mode,thermal_dt_s=thdt,route_dt_s=.234375 if name=='excess_route_refined' else .46875,mask=x['mask'])
                fields[name],cases[name]=compact(z);print(site,name,z['seconds'],z['rows'][-1]['debit_kg'],z['rows'][-1]['ice_kg'],z['rows'][-1]['liquid_kg'],z['rows'][-1]['remaining_heat_bank_J'],z['max_total_residual_J'],flush=True)
            assert np.array_equal(fields['excess'],fields['excess_full'])
            assert cases['excess']['release_events']==cases['excess_full']['release_events']
            assert all(np.all(fields[k]==0)for k in ('zero','insufficient','excess_sealed'))
            f=HERE/(site+'-melt-reference.npz');np.savez_compressed(f,**fields)
            a=fields['excess'];b=fields['excess_static_negative'];r=fields['excess_refined']
            out[site]=dict(input_npz_sha256=h,checkpoint_sha256=sha(f),source_cell=j,source_row_col=list(map(int,np.unravel_index(j,g.shape))),eligible_actual_cells=n,source_cell_area_m2=float(g.area[j]),source_cell_bed_m=float(g.z[j]),ice=vars(ice),powers=[vars(p)for p in powers],cases=cases,bitwise_full_dynamic=bool(np.array_equal(a,fields['excess_full'])),static_difference_L1_kg=float(np.abs(a-b).sum()*RHO),refine_difference_L1_kg=float(np.abs(a-r).sum()*RHO),refine_difference_Linf_kg=float(np.abs(a-r).max()*RHO),thermal_fine_difference_L1_kg=float(np.abs(r-fields['excess_thermal_fine']).sum()*RHO),route_refine_difference_L1_kg=float(np.abs(a-fields['excess_route_refined']).sum()*RHO),final_source_cell_kg=float(a.ravel()[j]*RHO),static_source_cell_kg=float(b.ravel()[j]*RHO),dynamic_face_visit_fraction=cases['excess']['face_visits']/cases['excess_full']['face_visits'])
            (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
            print(site,'summary',out[site]['static_difference_L1_kg'],out[site]['refine_difference_L1_kg'],flush=True)
if __name__=='__main__':main()
