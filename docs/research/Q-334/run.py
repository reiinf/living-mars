"""Reproduce the conditional Q334 screen from already pinned Q331/Q332 files."""
import argparse,hashlib,importlib.util,json,sys
from dataclasses import asdict
from pathlib import Path
from math import fsum
from bounds import Geometry,Material,screen,rectangle_upper
HERE=Path(__file__).resolve().parent
BASE='ff95eeb9f612022ba4e3b09004e9d63df6623ef9'
PINS={'protocol':'c5bd016dc8e1b4d9ac18dd891a4592f5c4c5bf0305a60b308e69aa3973b04c94',
      'Q331/results.json':'e39839ea42048f935f2c74a04063d9f61e0969cd1b2a8fdb0f627474c63e749a',
      'Q332/ledger.py':'5436aad1a64c15c56c6d5f2235f21d0aeb0459a5662b9b647f2ec9d8478a158b',
      'source_note':'a5ad65999df2348d871fa977c422bd661fdf6df8366c14cd41fa447fb1b120be'}
DAY=86400
def need(q,msg):
    if not q:raise AssertionError(msg)
def pinned(p,key):
    b=p.read_bytes()
    need(hashlib.sha256(b).hexdigest()==PINS[key],'pin mismatch '+str(p))
    return b
def load_ledger(p):
    pinned(p,'Q332/ledger.py')
    spec=importlib.util.spec_from_file_location('q332_ledger',p)
    m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m
    spec.loader.exec_module(m);return m
def run(q331,q332):
    pinned(HERE/'PROTOCOL.md','protocol')
    pinned(HERE/'SOURCE-NOTE.md','source_note')
    s=json.loads(pinned(q331/'results.json','Q331/results.json'))
    l=load_ledger(q332/'ledger.py')
    days={x['openingAge']:x for x in s['historicalWholeStepProjections']}
    eq={str(a):days[a]['fixedMassProjection']['heatSupply']['cp_W_m2'] for a in (0,233)}
    Eeq=s['reservoirProjection']['conditionalSumOfVaryingEndMassAtmosphereOnly_J_m2']
    central=Material(3000,826,2.63)
    low=Material(2500,800,1.7)
    high=Material(3100,1100,2.8)
    E_input={'conditional_Q331_proxy_W_m2':eq,
             'conditional_Q331_complete_days_J_m2':Eeq,'completed_days':s['reservoirProjection']['completedAge'],
             'note':'Uniform hydrostatic dry-column Cp equivalence, not measured flux or geologic energy demand'}
    geoms=[('localized',Geometry(.001,1000,10)),('distributed',Geometry(.1,10,.1))]
    times=(3600,DAY,30*DAY,233*DAY)
    out={}
    for name,g in geoms:
        c=screen(g,central,DAY)
        up=[rectangle_upper(g,low,high,t) for t in times]
        center=[screen(g,central,t) for t in times]
        for x,y in zip(center,up):
            need(x['log10_combined_J_m2']<=y['log10_joint_upper_J_m2']+1e-10,'center not bounded')
        out[name]={'geometry':asdict(g),'fH_m':g.f*g.H_m,'f_over_L_per_m':g.f/g.L_m,
            'conditional_stock_J_m2':{'low':g.f*g.H_m*low.C*g.dT,'illustrated':c['available_J_m2'],'high':g.f*g.H_m*high.C*g.dT},
            'conditional_steady_area_mean_W_m2':{
                'low':g.f*low.k_W_m_K*g.dT/g.L_m,'illustrated':c['steady_average_ceiling_W_m2'],'high':g.f*high.k_W_m_K*g.dT/g.L_m},
            'area_mean_ideal_steady_high_over_Q331_flux_scale':{a:up[-1]['max_steady_average_W_m2']/v for a,v in eq.items()},
            'local_steady_flux_W_m2_for_Q331_proxy_if_all_received':{a:v/g.f for a,v in eq.items()},
            'center_column_diffusion_time_s':g.L_m*g.L_m/central.alpha,
            'center_case':center,'rectangle_loose_upper':up,
            'loose_cumulative_upper_fraction_of_Q331_233d_scale':up[-1]['joint_upper_J_m2']/Eeq}
    need(out['localized']['fH_m']==out['distributed']['fH_m']==1.,'equal global stock failed')
    need(out['distributed']['conditional_stock_J_m2']==out['localized']['conditional_stock_J_m2'],'stock changed with geometry')
    # Necessary inequalities only; optimistic max property gives minimum area-thickness and contact fraction/depth ratio.
    threshold={'f_times_H_m_needed_from_stock_only':{n:Eeq/(m.C*50) for n,m in [('low_C',low),('illustrated_C',central),('high_C',high)]},
               'f_over_L_per_m_needed_for_ideal_steady_flux':{t:{n:v/(m.k_W_m_K*50) for n,m in [('low_k',low),('illustrated_k',central),('high_k',high)]} for t,v in eq.items()}}
    d=days[233]
    dmass=d['perSpeciesAirMassChange_kg_m2'];T0=d['sourceOpeningTempK'];Ti=290.
    need(set(dmass)==set(l.SPECIES),'unknown gas in Q331')
    advected=[];sensible=fsum(dm*l.h_j_kg(k,Ti,T0) for k,dm in dmass.items() if dm>0)
    for ref in (200.,250.):
        ps={k:dm*l.h_j_kg(k,Ti if dm>0 else T0,ref) for k,dm in dmass.items()}
        advected.append(dict(reference_K=ref,advected_J_m2_by_species=ps,net_advected_J_m2=fsum(ps.values())))
    shift=advected[1]['net_advected_J_m2']-advected[0]['net_advected_J_m2']
    pred=-fsum(dm*l.h_j_kg(k,250.,200.) for k,dm in dmass.items())
    need(abs(shift-pred)<1.e-6,'advected energy reference mismatch')
    return dict(block='Q334',research_only=True,base_commit=BASE,input_pins=PINS,
        q331_conditional_reference=E_input,material_screen={
            'min_example':asdict(low),'center_illustration':asdict(central),'max_example':asdict(high),
            'volume_heat_capacity_min_J_m3_K':low.C,'volume_heat_capacity_max_J_m3_K':high.C,
            'note':'Declared conditional constant-property rectangle; not statistical nor exhaustive basalt bounds'},
        hypotheses=out,necessary_inequalities=threshold,
        gas_port_illustration={'conditional_net_species_change_kg_m2':dmass,'assumed_single_positive_stream_T_K':Ti,
           'assumed_negative_stream_T_K':T0,'different_reference_records':advected,
           'gauge_shift_J_m2':shift,'gauge_shift_expected_J_m2':pred,
           'same_T0_reference_sensible_input_above_existing_air_J_m2':sensible,
           'note':'Net species updates treated as illustrative minimal separate streams; real gross streams and temperatures unknown; do not add sensible part again.'},
        external_heat={'J_m2_per_W_m2_per_86400_s':DAY,'radiation_value_not_assigned':True},
        decision='No real heat rate, reservoir geometry or geologic calibration follows. Two specified cold-passive hypotheses cannot provide the complete conditional Q331 energy proxy from their finite stores alone.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--q331',type=Path,default=HERE.parent/'Q-331');a.add_argument('--q332',type=Path,default=HERE.parent/'Q-332')
    v=a.parse_args();print(json.dumps(run(v.q331,v.q332),indent=2,ensure_ascii=False,allow_nan=False))
