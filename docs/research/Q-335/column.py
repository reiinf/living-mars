"""Research-only Q335 ideal dry energy columns. SI on a declared 1m² scenario."""
from dataclasses import replace
from math import fsum,isfinite
SIGMA=5.670374419e-8
DAY=86400
INCIDENT=147.24
ALBEDO=.25
ASR=INCIDENT*(1-ALBEDO)
REFLECTED=INCIDENT*ALBEDO
C_GROUND=600000.
CONDUCTANCE=1.5
BANK=100000.
TIN=290.
OPTICS=('transparent','black_isothermal')

def valid(x,name,nonnegative=False):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or not isfinite(x) or (nonnegative and x<0):
        raise ValueError(f'{name}: invalid scalar')
    return x
def fluxes(Tair,Tground,optics,*,G=CONDUCTANCE,solar=ASR):
    """Instantaneous SI thermal flux; internal LW signed ground→air."""
    for x,n in [(Tair,'air K'),(Tground,'ground K')]:
        if not 200<=valid(x,n)<=300:raise ValueError('declared caloric domain 200..300 K')
    valid(G,'contact W/m2/K',True);valid(solar,'ASR W/m2',True)
    if optics not in OPTICS:raise ValueError('unsupported ideal optical case')
    U=SIGMA*Tground**4
    if optics=='transparent':
        D=0.;internal=0.;out=U
        airloss=0.;groundloss=out
    else:
        D=SIGMA*Tair**4;internal=U-D;out=D
        airloss=out;groundloss=0.
    return dict(SW_absorbed=solar,ground_up_LW=U,air_down_LW=D,internal_LW=internal,
        out_LW=out,OLR_air=airloss,OLR_ground=groundloss,sensible=G*(Tground-Tair))

def setup(ledger,frame,reference_k,*,inlet_k=TIN):
    g=ledger.Gas.at(1.,frame['openingSpeciesMass_kg_m2'],frame['sourceOpeningTempK'],ref_k=reference_k)
    w=ledger.Surface.at(1.,C_GROUND,0.,frame['sourceOpeningTempK'])
    before=g;transfer=[]
    dm=frame['perSpeciesAirMassChange_kg_m2']
    if set(dm)!=set(ledger.SPECIES):raise ValueError('unknown dry species')
    for s in ledger.SPECIES:
        if dm[s]>=0:continue
        T=g.temp_k;g,q=ledger.gas_port(g,s,dm[s])
        transfer.append({'species':s,'delta_kg':dm[s],'stream_K':T,'signed_H_J':q})
    for s in ledger.SPECIES:
        if dm[s]<=0:continue
        g,q=ledger.gas_port(g,s,dm[s],inlet_k=inlet_k)
        transfer.append({'species':s,'delta_kg':dm[s],'stream_K':inlet_k,'signed_H_J':q})
    extH=fsum(x['signed_H_J'] for x in transfer)
    if abs(g.energy_j-before.energy_j-extH)>1.e-6:raise ArithmeticError('mass-port balance')
    for s,m in g.mass_by_species_kg.items():
        if abs(m-frame['closingSpeciesMass_kg_m2'][s])>1.e-10:raise ArithmeticError('species mass mismatch')
    return before,w,g,transfer,extH

def integrate(ledger,frame,reference_k,optics,connected,dt_s,*,G=CONDUCTANCE,solar=ASR,inlet_k=TIN):
    if optics not in OPTICS:raise ValueError('unsupported optical control')
    if not isinstance(connected,bool):raise ValueError('bank toggle required')
    if isinstance(dt_s,bool) or not isinstance(dt_s,int) or dt_s<=0 or DAY%dt_s:raise ValueError('step must divide model day')
    g0,w0,g1,ports,Hadv=setup(ledger,frame,reference_k,inlet_k=inlet_k)
    bank=BANK; qbank=BANK if connected else 0.
    if connected: g=replace(g1,energy_j=g1.energy_j+qbank);bank-=qbank
    else:g=g1
    w=w0
    def state(x,y,b):
        return dict(air_K=x.temp_k,ground_K=y.temp_k,gas_H_J=x.energy_j,ground_H_J=y.energy_j,
                    bank_J=b,gas_masses_kg=x.mass_by_species_kg,total_J=fsum((x.energy_j,y.energy_j,b)))
    start=state(g0,w0,BANK);after_ports=state(g1,w0,BANK);after_bank=state(g,w,bank)
    keys=('SW_absorbed','OLR_air','OLR_ground','out_LW','internal_LW','sensible','ground_up_LW','air_down_LW')
    acc={k:0. for k in keys};max_res=0.;failed=None;t=0
    for _ in range(DAY//dt_s):
        fl=fluxes(g.temp_k,w.temp_k,optics,G=G,solar=solar)
        q={k:fl[k]*dt_s for k in keys}
        air_e=g.energy_j+fsum((q['internal_LW'],q['sensible'],-q['OLR_air']))
        grd_e=w.energy_j+fsum((q['SW_absorbed'],-q['internal_LW'],-q['sensible'],-q['OLR_ground']))
        # Fail atomically at unsupported energy instead of decoding an extrapolated T.
        failures={}
        for name,x,e in [('air',g,air_e),('ground',w,grd_e)]:
            lo,hi=x.bounds_j
            if not lo<=e<=hi:failures[name]={'attempted_H_J':e,'permitted_H_J':[lo,hi]}
        if failures:
            failed={'attempted_end_s':t+dt_s,'reason':'caloric domain','nodes':failures,'signed_last_trial_energy_J':q}
            break
        ng,nw=replace(g,energy_j=air_e),replace(w,energy_j=grd_e)
        # Debit and credit same signed internal transfer; internal LW and contact never appear in ext sum.
        local_res=fsum((ng.energy_j,nw.energy_j,-g.energy_j,-w.energy_j,-q['SW_absorbed'],q['out_LW']))
        if abs(local_res)>1.e-6:raise ArithmeticError('single-step energy balance')
        max_res=max(max_res,abs(local_res));g,w=ng,nw
        for k in acc:acc[k]+=q[k]
        t+=dt_s
    final=state(g,w,bank)
    resid=fsum((final['total_J'],-start['total_J'],-Hadv,-acc['SW_absorbed'],acc['out_LW']))
    thermal_res=fsum((final['gas_H_J'],-after_bank['gas_H_J'],-acc['sensible'],-acc['internal_LW'],acc['OLR_air']))
    ground_res=fsum((final['ground_H_J'],-after_bank['ground_H_J'],acc['sensible'],acc['internal_LW'],acc['OLR_ground'],-acc['SW_absorbed']))
    if max(abs(resid),abs(thermal_res),abs(ground_res))>1.e-5:raise ArithmeticError('total or split ledger')
    return dict(optics=optics,bank_connected=connected,reference_K=reference_k,dt_s=dt_s,accepted_elapsed_s=t,
      status='complete_day' if t==DAY else 'unsupported_domain',blocked_step=failed,initial=start,after_ports=after_ports,after_bank=after_bank,
      last_valid=final,external_advected_J=Hadv,gas_ports=ports,direct_packet_J=qbank,
      integrated_J=acc,incident_SW_J=INCIDENT*t,reflected_SW_J=REFLECTED*t if solar==ASR else None,
      initial_balance_residual_J=resid,gas_balance_residual_J=thermal_res,ground_balance_residual_J=ground_res,
      max_single_step_residual_J=max_res)
def required_net(ledger,frame,reference_k,connected,*,inlet_k=TIN,solar=ASR):
    """Total-domain necessary energy residual ONLY, assumed final ground T unchanged."""
    g0,w0,g1,ports,Hadv=setup(ledger,frame,reference_k,inlet_k=inlet_k)
    target=ledger.Gas.at(1.,frame['closingSpeciesMass_kg_m2'],frame['sourceClosingTempK'],ref_k=reference_k)
    packet=BANK if connected else 0.
    q=fsum((target.energy_j,-g0.energy_j,-Hadv,-packet))
    return dict(reference_K=reference_k,bank_connected=connected,target_air_K=target.temp_k,
        assumed_target_ground_K=w0.temp_k,net_radiation_required_J=q,
        net_radiation_required_W_m2=q/DAY,OLR_required_given_assumed_ASR_W_m2=solar-q/DAY,
        change_required_net_W_m2_per_K_target_ground=C_GROUND/DAY,
        gas_target_after_ports_heat_J=target.energy_j-g1.energy_j,advected_J=Hadv)
