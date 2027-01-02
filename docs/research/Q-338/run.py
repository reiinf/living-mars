"""One fixed native-grid and lower-interface control using pinned Q337 operators."""
from pathlib import Path
import argparse,hashlib,sys,json
import numpy as np
HERE=Path(__file__).resolve().parent
BASE='08de2f5996ee23ab994709dd98d64fba316746b7'
PINS={'protocol':'e6b542d96dca7218b4be7de15eb7c63e98a911d182140bbb3eabe0323948d85a',
      'Q336/fixture.json':'41a6884b9823f485ed8d7b088b66f950c6e7c7d0e94a10dbaddcf374129138fa',
      'Q337/hdf.py':'05e576574bbe3d924d019bc807af30c3951f53f38f80c065cbf45e4030d3428b',
      'Q337/transfer.py':'5613c344b430767b1147a4bab508d38ee463013092d309baf850cb0c3dce4b96',
      'Q337/results.json':'cc481cf25501cf4a3176def6700cf6a4d97554f40338c2221beaf7905e0485ba'}
def need(x,msg):
    if not x:raise AssertionError(msg)
def pinned(p,k):
    b=p.read_bytes();need(hashlib.sha256(b).hexdigest()==PINS[k],'pin mismatch '+str(p));return b
def on_edges(source,edges,crossing,t):
    p=np.asarray(source['P_bottom_to_top_Pa']);T=np.asarray(source['T_interface_bottom_to_top_K'])
    edges=np.asarray(edges)
    need(edges[0]==p[0] and edges[-1]==p[-1] and np.all(np.diff(edges)<0),'physical pressure edges')
    need(crossing in edges,'missing T200 edge')
    eT=np.interp(np.log(edges),np.log(p[::-1]),T[::-1]);cen=np.sqrt(edges[:-1]*edges[1:])
    mid=np.interp(np.log(cen),np.log(p[::-1]),T[::-1]);dp=edges[:-1]-edges[1:]
    N=t.X*dp/t.G/t.M*t.NA/1.e4
    density=t.X*cen/(t.KB*mid)/1.e6
    need(np.all(N>0) and np.all(density>0),'column positivity')
    need(abs(dp.sum()-(p[0]-p[-1]))<1.e-9,'pressure mass mismatch')
    return dict(edges=edges,P=cen,T=mid,dp=dp,N=N,density=density,crossing=crossing,edgeT=eT)
def stats(pr,f,t):
    edges=pr['edges'];P=np.asarray(f['P_bottom_to_top_Pa']);bottom10=P[-1]+.9*(P[0]-P[-1])
    return dict(layer_count=len(pr['T']),surface_Pa=float(edges[0]),top_Pa=float(edges[-1]),first_layer_delta_Pa=float(pr['dp'][0]),
      first_layer_bottom_K=float(pr['edgeT'][0]),first_layer_top_K=float(pr['edgeT'][1]),
      first_layer_delta_K=float(pr['edgeT'][0]-pr['edgeT'][1]),first_layer_center_K=float(pr['T'][0]),
      edges_in_bottom_10pct_pressure_column=int(np.sum(edges>=bottom10)),
      source_native_interfaces_preserved=int(np.sum(np.isin(P,edges))),source_native_interface_total=len(P),
      pressure_mass_kg_m2=float(pr['dp'].sum()/t.G),center_mass_weighted_K=float(pr['dp']@pr['T']/pr['dp'].sum()),
      cold_pressure_mass_fraction=float(pr['dp'][pr['T']<200.].sum()/pr['dp'].sum()),crossing_Pa=pr['crossing'])
def evaluate(pr,f,t,k,c,sp,modes):
    line,cia,cold,pclamp,missing=t.optical_depths(k,c,pr,sp)
    F=t.planck_bins(sp['edges'],pr['T']);S=t.planck_bins(sp['edges'],[f['surface_K']])[0]
    rank=k['weights']/k['weights'].sum()
    out={}
    for name in modes:
        tau=line+cia[:,:,None]*np.where(cold,t.MODES[name],1.)[:,None,None]
        r=t.radiance_boundary(tau,F,S,rank)
        need(abs(r['boundary_flux_identity_residual_W_m2'])<1.e-7,'radiative boundary identity')
        r['signed_OLR_reference_error_W_m2']=r['OLR_W_m2']-f['source_dry_OLR_W_m2']
        r['signed_down_reference_error_W_m2']=r['down_surface_W_m2']-f['source_dry_down_surface_W_m2']
        r['conditional_both_numeric_within5']=max(abs(r['signed_OLR_reference_error_W_m2']),abs(r['signed_down_reference_error_W_m2']))<=5.
        out[name]=r
    if tuple(modes)==tuple(t.MODES):
        a,b,d=out.values()
        need(a['OLR_W_m2']>=b['OLR_W_m2']-1.e-9>=d['OLR_W_m2']-2.e-9,'cold CIA OLR monotonic')
        need(a['down_surface_W_m2']<=b['down_surface_W_m2']+1.e-9<=d['down_surface_W_m2']+2.e-9,'cold CIA down monotonic')
    return dict(grid=stats(pr,f,t),modes=out,line_P_clamped_layers=int(pclamp.sum()))
def dif(a,b):
    return {f'delta_{k}':a[k]-b[k] for k in ('OLR_W_m2','down_surface_W_m2')}
def main(q336,q337,optical):
    pinned(HERE/'PROTOCOL.md','protocol')
    fixture=json.loads(pinned(q336/'fixture.json','Q336/fixture.json'))
    pinned(q337/'hdf.py','Q337/hdf.py');pinned(q337/'transfer.py','Q337/transfer.py')
    old=json.loads(pinned(q337/'results.json','Q337/results.json'));oldrows={p['profile']:p for p in old['profiles']}
    sys.path.insert(0,str(q337.resolve()))
    import hdf,transfer as t
    need(Path(hdf.__file__).resolve()==(q337/'hdf.py').resolve() and Path(t.__file__).resolve()==(q337/'transfer.py').resolve(),'wrong Q337 imports')
    k,c=hdf.load(optical);sp=t.spectral_grid(k,c)
    need(len(sp['mid'])==old['spectral_subbins']==607,'spectral grid changed')
    rows=[]
    for f in fixture['profiles']:
        key=f['profile'];p=np.asarray(f['P_bottom_to_top_Pa'])
        log={n:t.pressure_grid(f,n) for n in (128,256)}
        cross=log[256]['crossing']
        ln={n:on_edges(f,log[n]['edges'],cross,t) for n in log}
        native=np.unique(np.r_[p,cross])[::-1]
        split=np.unique(np.r_[native,np.sqrt(native[:-1]*native[1:])])[::-1]
        need(len(split)==2*(len(native)-1)+1,'not a single midpoint split')
        n1=on_edges(f,native,cross,t);n2=on_edges(f,split,cross,t)
        need(np.all(np.isin(p,native)) and np.all(np.isin(native,split)),'native edges lost')
        a=evaluate(n1,f,t,k,c,sp,t.MODES);b=evaluate(n2,f,t,k,c,sp,t.MODES)
        z=oldrows[key]
        old_modes={'log128':z['coarse']['modes'],'log256':z['fine']['modes']}
        comparisons={}
        for name in t.MODES:
            n,m=a['modes'][name],b['modes'][name]
            me=dif(m,n)
            comparisons[name]=dict(native_to_split=me,
                split_minus_log128=dif(m,old_modes['log128'][name]),split_minus_log256=dif(m,old_modes['log256'][name]),
                native_minus_log256=dif(n,old_modes['log256'][name]),
                both_boundaries_refine_within1=max(map(abs,me.values()))<=1)
        row=dict(profile=key,reference=z['reference'],native=a,native_split=b,
            frozen_log128={'grid':stats(ln[128],f,t),'modes':old_modes['log128']},
            frozen_log256={'grid':stats(ln[256],f,t),'modes':old_modes['log256']},
            comparisons=comparisons,all_native_split_both_within1=all(v['both_boundaries_refine_within1'] for v in comparisons.values()),
            all_native_split_both_reference_within5=all(v['conditional_both_numeric_within5'] for v in b['modes'].values()),
            full_supported_optics=False,full_Q336_gate_pass=False,dense_followon_permitted=False)
        if key=='500hPa':
            src=ln[256]['edges']
            thresholds={'only_first_log256_interval':src[1],'bottom_10pct_pressure_column':p[-1]+.9*(p[0]-p[-1])}
            baseline=old_modes['log256']['clamp_200K'];target=b['modes']['clamp_200K']
            deltan=target['down_surface_W_m2']-baseline['down_surface_W_m2']
            hybrids={}
            for name,cut in thresholds.items():
                edges=np.unique(np.r_[src,p[p>=cut]])[::-1]
                need(np.all(np.isin(src,edges)) and len(edges)>len(src),'hybrid missing added native edges')
                rr=evaluate(on_edges(f,edges,cross,t),f,t,k,c,sp,('clamp_200K',))
                d=rr['modes']['clamp_200K']
                dr=dif(d,baseline)
                hybrids[name]=dict(threshold_Pa=float(cut),added_native_edges=len(edges)-len(src),**rr,minus_frozen_log256=dr,
                    delta_down_as_fraction_of_full_native_split_shift=dr['delta_down_surface_W_m2']/deltan if deltan else None)
            row['near_ground_attribution_clamp_only']=dict(frozen_to_full_native_split_down_shift_W_m2=deltan,
                hybrids=hybrids,note='Conditional nonlinear attribution; ratios are not additive independent causal fractions.')
        rows.append(row)
    return dict(block='Q338',base_commit=BASE,input_pins=PINS,external_optical_pins=hdf.PINS,source_interfaces_preserved=True,
        spectral_subbins=len(sp['mid']),actual_mu_nodes=4,actual_planck_nodes=8,cases=rows,
        decision='Numerical vertical-grid control only, not full optical-domain support or dense climate validation. No 144/193/223mbar follow-on.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--q336',type=Path,default=HERE.parent/'Q-336');a.add_argument('--q337',type=Path,default=HERE.parent/'Q-337')
    a.add_argument('--optical',type=Path,required=True,help='directory containing exact official CO2-k.h5 and CO2-CO2-CIA.h5')
    v=a.parse_args();print(json.dumps(main(v.q336,v.q337,v.optical),indent=2,ensure_ascii=False,allow_nan=False))
