"""One fixed physical-timing benchmark; prints a deterministic compact JSON."""
from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
from math import sqrt
import json
from response import *
PROTOCOL_SHA='95b23381418d281bdc3c091ea27a6101179704bb4660246ed405923a99eb5e24'
BASE='3c4d1b832b6e08a5c5122da43cb3d4721cfc9140'
def require(x,msg):
    if not x:raise AssertionError(msg)
def time_cross(fo,t,threshold):
    if t[-1]<threshold:return None
    for i in range(1,len(t)):
        if t[i]>=threshold and t[i]>t[i-1]:
            frac=(threshold-t[i-1])/(t[i]-t[i-1])
            return dict(interpolated_Fo=fo[i-1]+frac*(fo[i]-fo[i-1]),bracketing_Fo=[fo[i-1],fo[i]])
def run():
    require(sha256(Path(__file__).with_name('PROTOCOL.md').read_bytes()).hexdigest()==PROTOCOL_SHA,'protocol changed')
    p=Slab();E=p.reference_energy_j
    pairs=[]
    for t in (0.,10.,100.,1000.):
        th,tc,q=pair_exact(260,250,2000,2000,10,t)
        bh,bc,bq=pair_be(260,250,2000,2000,10,t)
        require(abs((th+tc)-510)<1.e-12 and th>=tc,'two-lump conservation')
        pairs.append(dict(t_s=t,exact_J=q,one_BE_J=bq,exact_source_K=th,exact_receiver_K=tc,
                          one_BE_receiver_K=bc))
    th,tc=260.,250.;splitq=0.
    for _ in range(10):th,tc,q=pair_be(th,tc,2000,2000,10,10.);splitq+=q
    require(abs(pair_exact(260,250,2000,2000,10,100)[2]-6321.205588285577)<1.e-8,'Q332 independent analytic case')
    fo=(.01,.03,.1,.25,.5,1.,2.)
    c,f=dirichlet_slab(p,40,fo),dirichlet_slab(p,80,fo,refine=True)
    require(f['max_balance_residual_J']/E<1.e-9 and f['max_temperature_overshoot_K']<1.e-9,'Dirichlet balance')
    exact=[];error=[]
    for a,b in zip(c['rows'],f['rows']):
        S=series_dirichlet(b['Fo'])
        out={'Fo':b['Fo'],'t_s':b['t_s'],'penetration_scale_m':sqrt(p.alpha_m2_s*b['t_s']),
            'analytic_right_J':E*S['right'],'analytic_left_J':E*S['left'],'analytic_stored_J':E*S['stored'],
            'analytic_right_flux_W':S['right_power']*p.delta_k*p.steady_g_w_k,
            'no_storage_steady_resistance_right_J':E*b['Fo'],'coarse_right_J':a['right_J'],'fine_right_J':b['right_J'],
            'fine_left_J':b['left_J'],'fine_path_stored_J':b['stored_J']}
        if b['Fo'] in (.1,.25,1.):
            for k,rawk in (('right','right_J'),('stored','stored_J')):
                err=abs(b[rawk]/E-S[k]);error.append(err)
                require(err<=.01,'1% of E benchmark verification failed')
        exact.append(out)
    ffo=(0.,.01,.03,.1,.25,.5,.75,1.,1.5,2.,3.,5.,7.5,10.,15.,20.,30.,50.)
    cases={}
    for h in (1.,100.):
        c0,b0=finite_slab(p,40,ffo,h),finite_slab(p,80,ffo,h,refine=True)
        for z in (c0,b0):
            require(z['max_balance_residual_J']/E<1.e-9,'finite path balance')
            require(z['max_step_temperature_overshoot_K']<1.e-9,'finite path min/max principle')
            require(z['max_step_entropy_decrease_J_K']<1.e-7,'finite path entropy decrease')
        rows=[]
        for a,b in zip(c0['rows'],b0['rows']):
            t=b['t_s'];fo0=b['Fo'];x=three_lump(p,h,t)
            _,tr2,_=no_path_storage(p,h,t)
            require(abs(b['E_source_left_J']+b['E_path_J']+b['E_receiver_J']-E)/E<1.e-9,'finite path stocks')
            rows.append(dict(Fo=fo0,t_s=t,
                distributed_source_K=b['hot_K'],distributed_receiver_K=b['receiver_K'],distributed_path_mean_K=b['path_mean_K'],
                distributed_path_face_range_K=b['path_face_range_K'],coarse_receiver_K=a['receiver_K'],
                three_lump_receiver_K=x[2],three_lump_path_K=x[1],two_lump_receiver_K=tr2,
                source_left_J=b['E_source_left_J'],stored_path_J=b['E_path_J'],recipient_received_J=b['E_receiver_J']))
        res=max(abs(z['distributed_receiver_K']-z['coarse_receiver_K']) for z in rows)
        require(res<.1,'40/80 receiver comparison failed protocol resolution')
        err=max(abs(z['distributed_receiver_K']-z['three_lump_receiver_K']) for z in rows)
        err2=max(abs(z['distributed_receiver_K']-z['two_lump_receiver_K']) for z in rows)
        onset={}
        def crossings(zs):return [time_cross(ffo,zs,p.cold_k+p.delta_k/3*fraction) for fraction in (.1,.5)]
        for label in ('distributed_receiver_K','coarse_receiver_K','three_lump_receiver_K','two_lump_receiver_K'):
            onset[label]=crossings([z[label] for z in rows])
        rel=[]
        for a,b in zip(onset['distributed_receiver_K'],onset['three_lump_receiver_K']):
            if a and b:rel.append(abs(b['interpolated_Fo']/a['interpolated_Fo']-1))
        cases[str(h)]=dict(
            h_W_m2_K=h,Bi=h*p.thickness_m/(2*p.conductivity_w_m_k),
            Fo_at_86400_s=86400/p.diffusion_s,rows=rows,thresholds=onset,
            max_coarse_fine_receiver_difference_K=res,
            max_three_lump_receiver_error_K=err,max_two_lump_receiver_error_K=err2,
            max_three_lump_onset_relative_discrepancy=max(rel) if len(rel)==2 else None,
            storage_aware_reduction_pass=err<=.3 and len(rel)==2 and max(rel)<=.1,
            max_observed_path_face_range_K=max(z['distributed_path_face_range_K'] for z in rows),
            max_path_center_range_K=b0['max_path_center_range_K'],
            numerical_balance_J=b0['max_balance_residual_J'],numerical_step_min_max_overshoot_K=b0['max_step_temperature_overshoot_K'],
            numerical_step_entropy_drop_J_K=b0['max_step_entropy_decrease_J_K'],
            numerical_step_endpoint_flux_residual_J=b0['max_step_endpoint_flux_residual_J'],
            steps=[c0['steps'],b0['steps']])
    return dict(block='Q333',researchOnly=True,baseCommit=BASE,protocol_sha256=PROTOCOL_SHA,parameters={**asdict(p),
        'alpha_m2_s':p.alpha_m2_s,'diffusion_scale_s':p.diffusion_s,'path_and_each_cap_capacity_J_K':p.capacity_j_k,
        'T_reference_initial_source_excess_J':E,'status':'chosen synthetic physically dimensional benchmark; no material identification from Mars'},
        pair_transfer=pairs,ten_BE_steps_100s_J=splitq,
        fixed_boundary_benchmark=dict(rows=exact,fine_steps=f['steps'],max_energy_residual_J=f['max_balance_residual_J'],
            max_error_at_declared_times_fraction_reference_E=max(error)),
        finite_receiver_experiment=dict(equilibrium_K=p.cold_k+p.delta_k/3,wrong_no_path_equilibrium_K=p.cold_k+p.delta_k/2,cases=cases),
        decision='Conditional mathematical/physical benchmark of known geometry only, not experimental validation. No real IX geological rate identified.')
if __name__=='__main__':print(json.dumps(run(),indent=2,ensure_ascii=False,allow_nan=False))
