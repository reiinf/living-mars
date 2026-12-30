"""Actual Q52 geometry, finite prescribed local donor; unpruned vs dynamic."""
from model import *
import hashlib,json
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def state_sha(a):return hashlib.sha256(a.astype('<f8').tobytes()).hexdigest()
def pick(g,v,mask):
    z=g.z.reshape(g.shape);H=q52.maxwet(g,v);inner=np.zeros(g.shape,bool);inner[1:-1,1:-1]=True
    lower=np.zeros(g.shape,bool)
    lower[1:-1,1:-1]=z[1:-1,1:-1]>np.minimum.reduce([z[:-2,1:-1],z[2:,1:-1],z[1:-1,:-2],z[1:-1,2:]])
    c=np.flatnonzero(inner&lower&(z>H+5)&(z<H+15)&(v==0)&~mask)
    if not len(c):raise ValueError('no eligible real source cell')
    return int(c[len(c)//2]),len(c)
def main():
    out={};q58.native()
    for site,h in EXPECTED.items():
        p=HERE.parent/'Q-52'/(site+'-reference.npz');assert sha(p)==h
        with np.load(p) as x:
            g=q48.Grid(x['z'],x['area'],x['dx'],float(x['dy']));v=x['initial'];m=x['mask'];base=x['final']
            j,n=pick(g,v,m);donor=Donor(j,float(g.z[j])+2.,400.,600.)
            pulses=[Pulse(900.,0,100.),Pulse(1500.,0,250.),Pulse(2400.,0,0.),Pulse(3300.,0,500.)]
            solver=Routing(g,v,[donor]);a=solver.run(pulses,mode='full',mask=m);print(site,'full',a['seconds'],flush=True)
            b=solver.run(pulses,mode='dynamic',mask=m);print(site,'dynamic',b['seconds'],b['face_history'],flush=True)
            assert np.array_equal(a['final'],b['final']) and a['donor_final']==b['donor_final'] and a['events']==b['events']
            c=solver.run(pulses,mode='static-negative-control',mask=m);print(site,'static invalid',c['seconds'],flush=True)
            d=Routing(g,v).run(mask=m,mode='dynamic');assert np.array_equal(d['final'],base)
            # Archive one exact full/dynamic state, plus static control for counterexample;
            # raw geometry/initial/baseline already pinned in Q52.
            fname=HERE/(site+'-source-reference.npz')
            np.savez_compressed(fname,full=a['final'],dynamic=b['final'],static_negative=c['final'],donor_final=np.asarray(b['donor_final']),source_cell=np.int64(j))
            F=a.pop('final');B=b.pop('final');C=c.pop('final');D=d.pop('final')
            difference=B-base;static_difference=B-C
            out[site]=dict(input_npz_sha256=h,source_cell=j,source_row_col=list(map(int,np.unravel_index(j,g.shape))),eligible_actual_cells=n,source_bed_relative_m=float(g.z[j]),source_area_m2=float(g.area[j]),donor=dict(cell=j,bed_m=donor.bed_m,area_m2=donor.area_m2,volume_m3=donor.volume_m3),pulses=[vars(x) for x in pulses],full=a,dynamic=b,static_negative=c,closed_reference=d,bitwise_full_dynamic=bool(np.array_equal(F,B)),closed_reference_bitwise=bool(np.array_equal(D,base)),final_sha256=state_sha(B),closed_reference_final_sha256=state_sha(D),source_checkpoint_sha256=sha(fname),source_cell_final_m3=float(B.ravel()[j]),static_source_cell_final_m3=float(C.ravel()[j]),field_change_vs_closed_L1_m3=float(np.abs(difference).sum()),difference_from_static_L1_m3=float(np.abs(static_difference).sum()),difference_from_static_Linf_m3=float(np.abs(static_difference).max()),difference_from_static_cells=int(np.count_nonzero(static_difference)),new_wet_cells_vs_closed=int(np.count_nonzero((B>0)&(base==0))),speedup=a['seconds']/b['seconds'],face_visits_reduction=1-b['face_visits']/a['face_visits'])
        (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
        print(site,'summary',out[site]['source_cell_final_m3'],out[site]['difference_from_static_L1_m3'],out[site]['speedup'],flush=True)
if __name__=='__main__':main()
