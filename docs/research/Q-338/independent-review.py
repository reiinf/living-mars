#!/usr/bin/env python3
"""Independent Q338 profile-grid attribution; reuse only the independent Q337 math."""
from pathlib import Path
import argparse,hashlib,importlib.util,json
import numpy as np
Q337_SHA='91f1cf24e7d514772b05663d9723fa30a3d44b05bd6d212c4aeed3927bd1fd50'
def load_qa(q337):
    fp=q337/'independent-review.py'
    assert hashlib.sha256(fp.read_bytes()).hexdigest()==Q337_SHA
    spec=importlib.util.spec_from_file_location('q337_independent_review',fp)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
def grid(q,p,kind):
    P=np.asarray(p['P_bottom_to_top_Pa']);T=np.asarray(p['T_interface_bottom_to_top_K'])
    assert np.all(np.diff(P)<0) and np.all(np.diff(T)<=0)
    # Exact original T(log P) crossing; source is monotone and has one crossing.
    i=np.flatnonzero((T[:-1]>200)&(T[1:]<200))
    assert len(i)==1;i=int(i[0])
    cross=np.exp(np.log(P[i])+(200-T[i])/(T[i+1]-T[i])*np.log(P[i+1]/P[i]))
    native=np.unique(np.r_[P,cross])[::-1]
    near=P[-1]+.9*(P[0]-P[-1])
    if kind=='native':
        ed=native
    elif kind=='native2':
        ed=np.sort(np.r_[native,np.sqrt(native[:-1]*native[1:])])[::-1]
    elif kind in ('log256','hybrid','hybrid_first'):
        ed=np.unique(np.r_[np.geomspace(P[0],P[-1],257),cross])[::-1]
        if kind=='hybrid':
            ed=np.unique(np.r_[ed,P[P>=near]])[::-1]
        if kind=='hybrid_first':
            ed=np.unique(np.r_[ed,P[P>=ed[1]]])[::-1]
    else: raise AssertionError
    assert ed[0]==P[0] and ed[-1]==P[-1] and np.all(np.diff(ed)<0)
    if kind.startswith('native'):
        assert all(e in ed for e in P)
    pc=np.sqrt(ed[:-1]*ed[1:]);dp=ed[:-1]-ed[1:]
    tc=np.interp(np.log(pc),np.log(P[::-1]),T[::-1])
    te=np.interp(np.log(ed),np.log(P[::-1]),T[::-1])
    N=q.X*q.NA*dp/(q.G*q.M*1e4)
    nd=q.X*pc/(q.KB*tc*1e6)
    assert abs(sum(dp)-(P[0]-P[-1]))<1e-10
    assert abs(np.sum(dp[tc<200])/sum(dp)-p['source_below_200K_CIA_mass_fraction'])<1e-12
    return dict(edges=ed,centers=pc,T=tc,Tedge=te,N=N,nd=nd,dp=dp,near=near,cross=cross)

def results(q,k,ci,p,kind):
    g=grid(q,p,kind)
    pc,t,N,nd=g['centers'],g['T'],g['N'],g['nd']
    e,line,cia,b=q.optics(k,ci,pc,t,N,nd)
    F=q.planck(e,t); Fs=q.planck(e,[p['surface_K']])[0]; w=k['weights']/sum(k['weights'])
    out=[]
    for fac in ((1.,) if kind.startswith('hybrid') else (0.,1.,2.)):
        tau=line+cia[:,:,None]*np.where(t<200,fac,1.)[:,None,None]
        O,D=q.flux(tau,F,Fs,w,'GL4')
        out.append(dict(profile=p['profile'],grid=kind,fac=fac,OLR_W_m2=O,downLW_W_m2=D,upLW_W_m2=float(sum(Fs)),
                        layers=len(t),cold_layers=int(sum(t<200)),first_layer_deltaP_Pa=float(g['dp'][0]),
                        first_layer_edge_deltaT_K=float(g['Tedge'][0]-g['Tedge'][1]),first_layer_center_T_K=float(t[0]),
                        source_pressure_mass_kg_m2=float(sum(g['dp'])/q.G),
                        source_pressure_mass_cold_fraction=float(sum(g['dp'][t<200])/sum(g['dp'])),
                        T200_crossing_Pa=float(g['cross']),bottom10_threshold_Pa=float(g['near']),
                        bottom10_native_edges=int(sum(np.asarray(p['P_bottom_to_top_Pa'])>=g['near'])),
                        center_P_clamped_layers=int(sum(pc<.1)),
                        source_native_interfaces_preserved=int(np.sum(np.isin(np.asarray(p['P_bottom_to_top_Pa']),g['edges']))),
                        edges_in_bottom_10pct_pressure_column=int(np.sum(g['edges']>=g['near'])),
                        center_mass_weighted_K=float(np.dot(g['dp'],t)/sum(g['dp'])),
                        surface_Pa=float(g['edges'][0]),top_Pa=float(g['edges'][-1])))
    assert all(out[i+1]['OLR_W_m2']<=out[i]['OLR_W_m2']+1e-9 and out[i+1]['downLW_W_m2']>=out[i]['downLW_W_m2']-1e-9 for i in range(len(out)-1))
    return out


def validate(q,q337,fixture,candidate,rr):
    x=json.loads(candidate.read_text())
    expected={'protocol':'e6b542d96dca7218b4be7de15eb7c63e98a911d182140bbb3eabe0323948d85a',
        'Q336/fixture.json':q.FIX_PIN,
        'Q337/hdf.py':'05e576574bbe3d924d019bc807af30c3951f53f38f80c065cbf45e4030d3428b',
        'Q337/transfer.py':'5613c344b430767b1147a4bab508d38ee463013092d309baf850cb0c3dce4b96',
        'Q337/results.json':'cc481cf25501cf4a3176def6700cf6a4d97554f40338c2221beaf7905e0485ba'}
    assert x['block']=='Q338' and x['input_pins']==expected and x['external_optical_pins']==q.PINS
    for name in ('hdf.py','transfer.py','results.json'):
        assert hashlib.sha256((q337/name).read_bytes()).hexdigest()==expected['Q337/'+name]
    assert hashlib.sha256(fixture.read_bytes()).hexdigest()==expected['Q336/fixture.json']
    assert x['source_interfaces_preserved'] is True and x['spectral_subbins']==607
    assert x['actual_mu_nodes']==4 and x['actual_planck_nodes']==8
    lookup={(z['profile'],z['grid'],z['fac']):z for z in rr}
    modes={'no_cold':0.,'clamp_200K':1.,'double_clamp_stress':2.}
    errors=[];n_cases=0
    def check(p,kind,computed,mode_names):
        nonlocal n_cases
        key=p['profile'];g=computed['grid']
        z=lookup[key,kind,1.]
        assert g['layer_count']==z['layers']
        assert g['source_native_interfaces_preserved']==z['source_native_interfaces_preserved']
        assert g['edges_in_bottom_10pct_pressure_column']==z['edges_in_bottom_10pct_pressure_column']
        for a,b in [('surface_Pa','surface_Pa'),('top_Pa','top_Pa'),
           ('first_layer_delta_Pa','first_layer_deltaP_Pa'),('first_layer_delta_K','first_layer_edge_deltaT_K'),
           ('first_layer_center_K','first_layer_center_T_K'),('pressure_mass_kg_m2','source_pressure_mass_kg_m2'),
           ('cold_pressure_mass_fraction','source_pressure_mass_cold_fraction'),('crossing_Pa','T200_crossing_Pa'),
           ('center_mass_weighted_K','center_mass_weighted_K')]:
            assert np.isclose(g[a],z[b],rtol=1e-12,atol=1e-10),(key,kind,a,g[a],z[b])
        if 'line_P_clamped_layers' in computed:
            assert computed['line_P_clamped_layers']==z['center_P_clamped_layers']
        for mode in mode_names:
            y=computed['modes'][mode];r=lookup[key,kind,modes[mode]]
            n_cases+=1
            for a,b in [('OLR_W_m2','OLR_W_m2'),('down_surface_W_m2','downLW_W_m2'),('up_surface_W_m2','upLW_W_m2')]:
                e=abs(y[a]-r[b]);errors.append(e);assert e<1e-6,(key,kind,mode,a,e)
            assert y['down_top_W_m2']==0.
            assert abs(y['net_divergence_W_m2']-(y['OLR_W_m2']-(y['up_surface_W_m2']-y['down_surface_W_m2'])))<1e-7
            assert max(abs(y['OLR_W_m2']-p['reference']['OLR_W_m2']),abs(y['down_surface_W_m2']-p['reference']['down_surface_W_m2']))<=5.
    for p in x['cases']:
        key=p['profile']
        assert p['full_supported_optics'] is False and p['full_Q336_gate_pass'] is False and p['dense_followon_permitted'] is False
        for label,kind in [('native','native'),('native_split','native2'),('frozen_log256','log256')]:
            check(p,kind,p[label],modes)
        assert p['all_native_split_both_within1'] and p['all_native_split_both_reference_within5']
        for mode,f in modes.items():
            n,m=lookup[key,'native',f],lookup[key,'native2',f]
            dz=max(abs(m['OLR_W_m2']-n['OLR_W_m2']),abs(m['downLW_W_m2']-n['downLW_W_m2']))
            assert dz<=1. and p['comparisons'][mode]['both_boundaries_refine_within1']
        if key=='500hPa':
            data=p['near_ground_attribution_clamp_only']
            l=lookup[key,'log256',1.]['downLW_W_m2'];n2=lookup[key,'native2',1.]['downLW_W_m2']
            assert abs(data['frozen_to_full_native_split_down_shift_W_m2']-(n2-l))<1e-6
            for name,kind,added in [('only_first_log256_interval','hybrid_first',2),('bottom_10pct_pressure_column','hybrid',4)]:
                h=data['hybrids'][name];check(p,kind,h,('clamp_200K',))
                assert h['added_native_edges']==added
                hD=lookup[key,kind,1.]['downLW_W_m2']
                assert abs(h['minus_frozen_log256']['delta_down_surface_W_m2']-(hD-l))<1e-6
                assert abs(h['delta_down_as_fraction_of_full_native_split_shift']-(hD-l)/(n2-l))<1e-6
    assert n_cases==20
    print(f"PASS: {n_cases} independent grid results (12 native/split, 6 frozen log256, 2 hybrids), max boundary discrepancy {max(errors):.3g} W/m². All paired native screens pass; no full optical support.")

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--q337',type=Path,required=True)
    a.add_argument('--optical',type=Path,required=True)
    a.add_argument('--fixture',type=Path,required=True)
    a.add_argument('--candidate',type=Path,default=Path(__file__).resolve().with_name('results.json'))
    args=a.parse_args()
    q=load_qa(args.q337);k,ci,profiles=q.load(args.optical,args.fixture)
    rr=[z for p in profiles for kind in ('log256','native','native2') for z in results(q,k,ci,p,kind)]
    rr.extend(z for kind in ('hybrid','hybrid_first') for z in results(q,k,ci,profiles[-1],kind))
    validate(q,args.q337,args.fixture,args.candidate,rr)
    print(json.dumps(rr,indent=2))

