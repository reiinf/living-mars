"""Pinned conditional gas/ground/radiation comparison; no canonical code changes."""
from pathlib import Path
from math import fsum
import hashlib,sys,importlib.util,argparse,json
from column import *
HERE=Path(__file__).resolve().parent
BASE='158546725e557c307ed31e3a7214d5a33978446e'
PINS={'protocol':'ac8bf81ac465449067295e8738f1bc436e65ed2bc18813d527c8f8ca7633b9b4',
 'Q331/results.json':'e39839ea42048f935f2c74a04063d9f61e0969cd1b2a8fdb0f627474c63e749a',
 'Q332/ledger.py':'5436aad1a64c15c56c6d5f2235f21d0aeb0459a5662b9b647f2ec9d8478a158b',
 'radiation_source':'1cdee31573da4a88abcfaba6551d994a98268ab18bff277ee72fcbf9827b3319'}
def need(x,msg):
    if not x:raise AssertionError(msg)
def pinned(p,k):
    b=p.read_bytes();need(hashlib.sha256(b).hexdigest()==PINS[k],'pin mismatch '+str(p));return b
def load_ledger(p):
    pinned(p,'Q332/ledger.py')
    spec=importlib.util.spec_from_file_location('q332_ledger',p)
    m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);return m
def run(q331,q332):
    pinned(HERE/'PROTOCOL.md','protocol');pinned(HERE/'RADIATION-SOURCE.md','radiation_source')
    prior=json.loads(pinned(q331/'results.json','Q331/results.json'))
    l=load_ledger(q332/'ledger.py')
    days={x['openingAge']:x for x in prior['historicalWholeStepProjections']}
    rows=[];pairs=[];targets=[];gauge=[];resolution=[]
    for age in (0,233):
        fr=days[age];T0=fr['sourceOpeningTempK']
        for connected in (False,True):
            x=required_net(l,fr,200.,connected)
            y=required_net(l,fr,250.,connected)
            need(abs(x['net_radiation_required_J']-y['net_radiation_required_J'])<1.e-5,'required net gauge shift')
            targets.append({'opening_age':age,**x,'required_net_second_ref250_J':y['net_radiation_required_J']})
        for opt in OPTICS:
            pair={}
            for connected in (False,True):
                a=integrate(l,fr,200.,opt,connected,600)
                b=integrate(l,fr,200.,opt,connected,300)
                z=integrate(l,fr,250.,opt,connected,600)
                need(a['status']==z['status'] and a['accepted_elapsed_s']==z['accepted_elapsed_s'],'gauge altered domain crossing')
                diffs=[abs(a['last_valid'][k]-z['last_valid'][k]) for k in ('air_K','ground_K')]
                fluxdiff=max(abs(a['integrated_J'][k]-z['integrated_J'][k]) for k in a['integrated_J'])
                need(max(diffs)<1.e-10 and fluxdiff<1.e-5,'gauge changed physical path')
                dm=fr['perSpeciesAirMassChange_kg_m2']
                gauge_pred=-fsum(dm[s]*l.h_j_kg(s,250.,200.) for s in l.SPECIES)
                gauge_act=z['external_advected_J']-a['external_advected_J']
                need(abs(gauge_pred-gauge_act)<1.e-6,'advected energy reference shift')
                gauge.append(dict(opening_age=age,optics=opt,connected=connected,elapsed_s=a['accepted_elapsed_s'],
                    max_physical_T_difference_K=max(diffs),max_integrated_flux_difference_J=fluxdiff,
                    advected_reference_change_J=gauge_act,expected_advected_reference_change_J=gauge_pred))
                need(a['status']==b['status'],'coarse/fine changed domain decision')
                if a['status']=='complete_day':
                    err=[abs(a['last_valid'][k]-b['last_valid'][k]) for k in ('air_K','ground_K')]
                    need(max(err)<.1,'protocol timestep check')
                    comparison=dict(max_final_T_change_K=max(err))
                    pair[connected]=b
                else:
                    # Each ends before an unsupported energy. No mismatched elapsed endpoints compared as temperatures.
                    comparison=dict(time_of_unsupported_step_s=[a['blocked_step']['attempted_end_s'],b['blocked_step']['attempted_end_s']])
                resolution.append(dict(opening_age=age,optics=opt,connected=connected,**comparison))
                # Keep the more resolved physical path, but retain the coarse test and gauge closure summaries.
                rows.append(dict(opening_age=age,opening_mass_kg_m2=fr['totalOpeningMass_kg_m2'],
                    canonical_target_temperature_K=fr['sourceClosingTempK'],
                    after_ports_mass_kg_m2=fr['totalClosingMass_kg_m2'],
                    canonical_conditional_temperature_source_net_W_m2=fr['fixedMassProjection']['net']['cp_W_m2'],
                    case=b))
            if len(pair)==2:
                x,y=pair[False],pair[True]
                dH=fsum((y['last_valid']['gas_H_J'],y['last_valid']['ground_H_J'],-x['last_valid']['gas_H_J'],-x['last_valid']['ground_H_J']))
                dOlr=y['integrated_J']['out_LW']-x['integrated_J']['out_LW']
                residual=dH-(BANK-dOlr)
                need(abs(residual)<1.e-5,'paired heat storage on/off')
                pairs.append(dict(opening_age=age,optics=opt,status='both_full_days',
                    direct_delta_air_K=y['last_valid']['air_K']-x['last_valid']['air_K'],
                    direct_delta_ground_K=y['last_valid']['ground_K']-x['last_valid']['ground_K'],
                    direct_delta_outgoing_mean_W_m2=dOlr/DAY,
                    extra_air_plus_ground_energy_J=dH,extra_outgoing_energy_J=dOlr,pair_energy_residual_J=residual))
            else:
                pairs.append(dict(opening_age=age,optics=opt,status='last_valid_states_only; no full-day comparison'))
    return dict(block='Q335',research_only=True,base_commit=BASE,input_pins=PINS,
        assumptions=dict(area_m2=1.,day_s=DAY,ground_C_J_m2_K=C_GROUND,sensible_conductance_W_m2_K=CONDUCTANCE,
          inlet_K=TIN,incident_SW_sphere_mean_W_m2=INCIDENT,conditional_albedo=ALBEDO,absorbed_SW_W_m2=ASR,
          blackbody_sigma=SIGMA,finite_packet_and_bank_J=BANK,optical_branches=list(OPTICS)),
        trajectories=rows,time_step_checks=resolution,gauge_checks=gauge,paired_source_effect=pairs,
        conditional_necessary_radiative_balance_not_fitted=targets,
        decision='Conditional idealized radiation and open-column ledger only. No validated real dense OLR or SW profile; no canonical IX change.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--q331',type=Path,default=HERE.parent/'Q-331');a.add_argument('--q332',type=Path,default=HERE.parent/'Q-332');v=a.parse_args()
    print(json.dumps(run(v.q331,v.q332),indent=2,ensure_ascii=False,allow_nan=False))
