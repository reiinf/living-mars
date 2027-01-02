"""One reproducible, finite calorimeter demonstration. Prints JSON, writes nothing."""
import argparse, hashlib, json
from pathlib import Path
from math import fsum
from ledger import Gas, Source, Surface, SPECIES, JANAF, TM, contact, gas_port, boundary

HERE=Path(__file__).resolve().parent
BASE='03dce17f5c03e4c90b9846669295fba97d8eb0a5'
PINS={'protocol':'16099306e02b897e005dac9ff2f820ee43f18c2539b2a6c3a58dde21d736a488',
      'Q331/results.json':'e39839ea42048f935f2c74a04063d9f61e0969cd1b2a8fdb0f627474c63e749a',
      'Q331/sources/SOURCES.json':'50ee9603a703c4c67452e6b11151f8d1155812531909ff53dbb193d74f9a3202'}
def need(x,msg):
    if not x: raise AssertionError(msg)
def near(a,b,msg,atol=2e-6):
    need(abs(a-b)<=atol,msg+f': {a}, {b}')
def read_pinned(path,key):
    raw=path.read_bytes()
    need(hashlib.sha256(raw).hexdigest()==PINS[key],f'input mismatch: {path}')
    return raw
def run(qdir):
    read_pinned(HERE/'PROTOCOL.md','protocol')
    prior=json.loads(read_pinned(qdir/'results.json','Q331/results.json'))
    rows=json.loads(read_pinned(qdir/'sources'/'SOURCES.json','Q331/sources/SOURCES.json'))['gas_thermochemistry']['entries']
    labels={'co2':'CO2','n2':'N2','ar':'Ar','o2':'O2','co':'CO'}
    for species,(mm,table) in JANAF.items():
        row=rows[labels[species]]
        measured={200.:row['cp_200'],298.15:row['cp_29815'],300.:row['cp_300']}
        if 'cp_250' in row: measured[250.]=row['cp_250']
        need(mm==row['molar_mass_g_mol'] and dict(table)==measured,f'changed JANAF reference: {species}')
    frames={j['openingAge']:j for j in prior['historicalWholeStepProjections']}
    def air(age,t,ref=TM): return Gas.at(1.,frames[age]['openingSpeciesMass_kg_m2'],t,ref)
    def pose(s,g,w):
        return {'source_J':s.energy_j,'source_K':s.temp_k,'air_H_J':g.energy_j,'air_K':g.temp_k,
                'air_kg':sum(g.masses),'surface_H_J':w.energy_j,'surface_K':w.temp_k,
                'water_kg':w.water_kg,'ice_kg':w.ice_kg,'liquid_kg':w.liquid_kg}
    def total(s,g,w): return fsum((s.energy_j,g.energy_j,w.energy_j))
    contrast=[]
    for age in (0,233):
        g=air(age,250.); s=Source.at(1,100000,10000,280)
        sout,gout,amount=contact(s,g,area_m2=1.,conductance_w_m2_k=10.,dt_s=3600.)
        need(amount==100000. and sout.energy_j==0.,'stock not exhausted in comparison')
        near(gout.energy_j-g.energy_j,amount,'source/air balance')
        h_reconstruction=gout.h_at(gout.temp_k)-gout.energy_j
        near(h_reconstruction,0.,'T inversion')
        contrast.append({'IX_opening_age_mass_and_composition_only':age,
                         'gas_kg_m2':fsum(g.masses),'gas_kg_m2_by_species':g.mass_by_species_kg,
                         'opening_K':g.temp_k,'delivered_J_m2':amount,'closing_K':gout.temp_k,
                         'delta_K':gout.temp_k-g.temp_k,'source_left_J_m2':sout.energy_j,
                         'H_from_recovered_temperature_minus_stored_J':h_reconstruction})
    def integrated(ref):
        g=air(233,frames[233]['sourceOpeningTempK'],ref)
        s=Source.at(1.,100000.,40000.,282.); w=Surface.at(1.,75000.,1.5,TM,.5)
        initial=pose(s,g,w); initial_e=total(s,g,w); initial_species=g.mass_by_species_kg
        log=[]; external_heat=0.; advected=0.; ext_mass={k:0. for k in SPECIES}
        def event(name,kind,j,prev,**more):
            known_ext=j if kind in ('advected external','imposed boundary') else 0.
            resid=(total(s,g,w)-prev)-known_ext
            near(resid,0.,name+' single-event conservation')
            st=pose(s,g,w)
            near(g.h_at(st['air_K']),g.energy_j,name+' inversion')
            near(w.ice_kg+w.liquid_kg,initial['water_kg'],name+' condensed water',1.e-12)
            log.append({'event':name,'ledger':kind,'signed_amount_J':j,
                        'event_total_residual_J':resid,**more,'after':st})
        prev=total(s,g,w); g,q=gas_port(g,'co2',8.,inlet_k=290.); advected+=q; ext_mass['co2']+=8.
        event('inlet CO2','advected external',q,prev,delta_CO2_kg=8.,inlet_K=290.)
        prev=total(s,g,w); s,w,q=contact(s,w,area_m2=1.,conductance_w_m2_k=5.,dt_s=3600.)
        event('source to protected soil/water','internal debit and credit',q,prev)
        prev=total(s,g,w); w,g,q=contact(w,g,area_m2=1.,conductance_w_m2_k=2.,dt_s=3600.)
        event('protected soil/water to air','internal debit and credit',q,prev)
        prev=total(s,g,w); w,q=boundary(w,area_m2=1.,flux_w_m2=-120.,dt_s=3600.); external_heat+=q
        event('imposed cooling calorimetry, not OLR','imposed boundary',q,prev)
        prev=total(s,g,w); out_t=g.temp_k; g,q=gas_port(g,'co2',-1.); advected+=q; ext_mass['co2']-=1.
        event('outlet CO2','advected external',q,prev,delta_CO2_kg=-1.,outlet_K=out_t)
        prev=total(s,g,w); s,w,q=contact(s,w,area_m2=1.,conductance_w_m2_k=5.,dt_s=3600.)
        event('second heat request','internal debit and credit',q,prev)
        need(s.energy_j==0 and q==0,'spent source transferred twice')
        need(w.liquid_kg==0 and w.temp_k<TM,'declared cooling case did not freeze')
        close=pose(s,g,w); last=total(s,g,w)
        conservation=fsum((last,-initial_e,-external_heat,-advected))
        near(conservation,0.,'whole scenario conservation')
        dm={k:g.mass_by_species_kg[k]-initial_species[k]-ext_mass[k] for k in SPECIES}
        need(max(abs(z) for z in dm.values())<=2e-12,'species balance')
        return {'gas_ref_K':ref,'area_m2':1.,'opening':initial,'events':log,'closing':close,
                'initial_total_J':initial_e,'final_total_J':last,'external_heat_J':external_heat,
                'net_advected_J':advected,'net_external_mass_by_species_kg':ext_mass,
                'total_energy_residual_J':conservation,'tagged_gas_mass_residual_kg':dm,
                'net_condensed_water_change_kg':close['water_kg']-initial['water_kg']}
    a,b=integrated(200.),integrated(250.)
    dts=[]; dliq=[]; dqs=[]
    for ea,eb in zip(a['events'],b['events']):
        for k in ('air_K','surface_K','source_K'): dts.append(abs(ea['after'][k]-eb['after'][k]))
        dliq.append(abs(ea['after']['liquid_kg']-eb['after']['liquid_kg']))
        if ea['ledger']=='internal debit and credit': dqs.append(abs(ea['signed_amount_J']-eb['signed_amount_J']))
    def delta_e(z): return z['final_total_J']-z['initial_total_J']
    ref_shift_dh=(delta_e(b)-delta_e(a))-(b['net_advected_J']-a['net_advected_J'])
    near(max(dts),0.,'reference changed temperatures',1e-10)
    near(max(dliq),0.,'reference changed stable phases',1e-12)
    near(max(dqs),0.,'reference changed internal heat')
    near(ref_shift_dh,0.,'open-mass gauge changed unmatched energy')
    return {'block':'Q332','research_only':True,'base_commit':BASE,'input_sha256':PINS,
            'units':'SI; constructed 1 m2 calorimeters; retained gas masses/composition are IX model outputs, not field observations',
            'identical_finite_packet_in_two_different_gas_columns':contrast,
            'delta_T_genesis_mass_over_age233_mass':contrast[0]['delta_K']/contrast[1]['delta_K'],
            'open_single_column':a,'same_open_experiment_shifted_gas_reference':b,
            'cross_gauge_audit':{'max_temperature_difference_K':max(dts),
                                'max_liquid_difference_kg':max(dliq),'max_internal_heat_difference_J':max(dqs),
                                'delta_total_shift_minus_external_enthalpy_shift_J':ref_shift_dh},
            'decision':'GO only for this one-column energy/mass transfer bookkeeping. NO-GO for physics IX or a Mars water/radiation forecast.'}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--q331',type=Path,default=HERE.parent/'Q-331',help='directory containing pinned Q331 results and sources')
    args=p.parse_args()
    print(json.dumps(run(args.q331),ensure_ascii=False,allow_nan=False,indent=2))
