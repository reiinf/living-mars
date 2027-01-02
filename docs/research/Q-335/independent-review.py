import argparse, hashlib, json
from pathlib import Path
SIG=5.670374419e-8
DAY=86400.
G=1.5
CG=600000.
ASR=147.24*.75
E_SOURCE=100000.
parser=argparse.ArgumentParser(description='Independent Q335 benchmark: RK4 temperature-space integration; no candidate solver or data-derived fitting.')
parser.add_argument('--q331',type=Path,default=Path(__file__).resolve().parents[1]/'Q-331')
parser.add_argument('--candidate',type=Path,default=Path(__file__).resolve().with_name('results.json'))
args=parser.parse_args()
Q331=args.q331/'results.json'
blob=Q331.read_bytes()
assert hashlib.sha256(blob).hexdigest()=='e39839ea42048f935f2c74a04063d9f61e0969cd1b2a8fdb0f627474c63e749a'
q=json.loads(blob)
cp={r['species']:r['cpMassKnots'] for r in q['sourceCp']}
def c(s,t):
    assert 200<=t<=300
    for (a,ca),(b,cb) in zip(cp[s],cp[s][1:]):
        if t<=b: return ca+(cb-ca)*(t-a)/(b-a)
    raise AssertionError
def primitive(s,t):
    assert 200<=t<=300
    result=0.
    for (a,ca),(b,cb) in zip(cp[s],cp[s][1:]):
        end=min(t,b)
        if end>a: result+=(end-a)*(ca+c(s,end))/2
        if t<=b:return result
    raise AssertionError
def hs(s,t,ref): return primitive(s,t)-primitive(s,ref)
def H(ms,t,ref):return sum(m*hs(s,t,ref) for s,m in ms.items())
def invert(ms,h,ref):
    a,b=200.,300.
    assert H(ms,a,ref)<=h<=H(ms,b,ref)
    for _ in range(60):
        t=(a+b)/2
        if H(ms,t,ref)<h:a=t
        else:b=t
    return (a+b)/2
def mass_ports(r,ref):
    old=r['openingSpeciesMass_kg_m2']; new=r['closingSpeciesMass_kg_m2']; T0=r['sourceOpeningTempK']
    ha=H(old,T0,ref)
    # all outflow first at common initial T; no T change (ideal tagged isothermal removal)
    hadv=sum((new[s]-m)*hs(s,290 if new[s]>m else T0,ref) for s,m in old.items())
    T_after=invert(new,ha+hadv,ref)
    return old,new,T0,ha,hadv,T_after
def ode(new,T0,lw,ref=200.,dt=60):
    # independently integrate temperatures plus cumulative OLR, sensible contact, longwave coupling
    # T after fixed mass pulse and optional direct source packet is provided by caller
    air0,ground0=T0
    def deriv(y):
        Ta,Tg=y[:2]
        assert 200<=Ta<=300 and 200<=Tg<=300
        C=sum(m*c(s,Ta) for s,m in new.items())
        thermal=G*(Tg-Ta)
        rad=(SIG*(Tg**4-Ta**4) if lw=='black' else 0.)
        olr=SIG*(Ta if lw=='black' else Tg)**4
        dHa=thermal+rad-(olr if lw=='black' else 0.)
        dHs=ASR-thermal-rad-(olr if lw=='transparent' else 0.)
        return [dHa/C,dHs/CG,olr,thermal,rad]
    y=[air0,ground0,0.,0.,0.]
    def step(y,dt):
        a=deriv(y)
        b=deriv([x+dt/2*d for x,d in zip(y,a)])
        c1=deriv([x+dt/2*d for x,d in zip(y,b)])
        d=deriv([x+dt*v for x,v in zip(y,c1)])
        yn=[x+dt*(a0+2*b0+2*c0+d0)/6 for x,a0,b0,c0,d0 in zip(y,a,b,c1,d)]
        if not (200<=yn[0]<=300 and 200<=yn[1]<=300):raise ValueError('domain')
        return yn
    for k in range(round(DAY/dt)):
        try: y=step(y,dt)
        except (ValueError,AssertionError):
            lo,hi=0.,dt
            for _ in range(40):
                m=(lo+hi)/2
                try: yn=step(y,m);lo=m
                except (ValueError,AssertionError):hi=m
            return {'domain_stop_s':k*dt+lo,'last_valid_Ta':step(y,lo)[0],'last_valid_Tg':step(y,lo)[1]}
    Ta,Tg,olr,qsen,qir=y
    dHa=H(new,Ta,ref)-H(new,air0,ref)
    dHs=CG*(Tg-ground0)
    return {'Ta':Ta,'Tg':Tg,'OLR_mean':olr/DAY,'thermal_J':qsen,'groundGasLW_J':qir,'H_a_change_J':dHa,'H_s_change_J':dHs,'resid_from_continuous':dHa+dHs-ASR*DAY+olr}

def discrete_reference(r,src,lw,ref=200.,dt=600.):
    """Independent arithmetic using energy as variable, explicit declared common-time update."""
    old,new,t0,h0,adv,tpost=mass_ports(r,ref)
    ha=h0+adv+E_SOURCE*src; ground=0.
    bank=E_SOURCE*(not src)
    solar=olr=conduction=lw_internal=0.
    n=0
    for _ in range(round(DAY/dt)):
        ta=invert(new,ha,ref); ts=t0+ground/CG
        qsw=ASR*dt; qcond=G*(ts-ta)*dt
        qout=SIG*(ts if lw=='transparent' else ta)**4*dt
        qint=SIG*(ts**4-ta**4)*dt if lw=='black' else 0.
        nh=ha+qcond+qint-(qout if lw=='black' else 0.)
        ng=ground+qsw-qcond-qint-(qout if lw=='transparent' else 0.)
        if not(H(new,200.,ref)<=nh<=H(new,300.,ref) and 200<=t0+ng/CG<=300):break
        ha,ground=nh,ng;solar+=qsw;olr+=qout;conduction+=qcond;lw_internal+=qint;n+=1
    ta=invert(new,ha,ref); ts=t0+ground/CG
    duration=n*dt
    closure=(ha-h0)+ground+bank-E_SOURCE-(adv+solar-olr)
    assert abs(closure)<.0001
    return {'age':r['openingAge'],'radiation':lw,'source':src,'Ta':ta,'Tg':ts,'accepted_s':duration,'advected_J':adv,
            'bank_remaining_J':bank,'solar_J':solar,'olr_J':olr,'conduction_J':conduction,'lw_internal_J':lw_internal,
            'air_net_storage_J':ha-h0,'ground_net_storage_J':ground,'closure_J':closure}

def cases():
    all0=[]
    for r in [q['historicalWholeStepProjections'][0],q['historicalWholeStepProjections'][-1]]:
        assert r['openingAge'] in (0,233)
        ref=200.
        old,new,t0,h0,adv,tpost=mass_ports(r,ref)
        for lw in ('transparent','black'):
            group=[]
            for src in [False,True]:
                after=invert(new,h0+adv+E_SOURCE*src,ref)
                res=ode(new,(after,t0),lw,ref=ref)
                target_H=H(new,r['sourceClosingTempK'],ref)-h0
                needed=(target_H-adv-E_SOURCE*src)/DAY
                res.update(age=r['openingAge'],radiation=lw,source=src,advected_J=adv,post_mass_T=tpost,air0=after,required_net_W_if_ground_fixed=needed,required_OLR_W_if_ground_fixed=ASR-needed)
                group.append(res); all0.append(res)
                if 'domain_stop_s' not in res: assert abs(res['resid_from_continuous'])<.1
                # independent gauge: all target net flux differences invariant when masses change
                for ref2 in (250.,273.15):
                    _,_,_,h02,adv2,tpost2=mass_ports(r,ref2)
                    assert abs(tpost2-tpost)<1e-10
                    target2=H(new,r['sourceClosingTempK'],ref2)-h02
                    assert abs((target2-adv2-E_SOURCE*src)/DAY-needed)<1e-9
            a,b=group
            if 'domain_stop_s' in a or 'domain_stop_s' in b:
                print(f"age {r['openingAge']} {lw}: unsupported domain, crossing(approx) {a['domain_stop_s']:.3f}s/off, {b['domain_stop_s']:.3f}s/on");continue
            receiver_difference=H(new,b['Ta'],ref)-H(new,a['Ta'],ref)+CG*(b['Tg']-a['Tg'])
            closure=receiver_difference-(E_SOURCE-DAY*(b['OLR_mean']-a['OLR_mean']))
            assert abs(closure)<.1
            print(f"age {r['openingAge']} {lw}: Ta difference {b['Ta']-a['Ta']:+.9f} K, Tg difference {b['Tg']-a['Tg']:+.9f} K, OLR mean difference {b['OLR_mean']-a['OLR_mean']:+.9f} W/m²; source required OLR difference {b['required_OLR_W_if_ground_fixed']-a['required_OLR_W_if_ground_fixed']:.9f} W/m²")
    return all0

def compare_candidate(rows, continuous):
    dct=json.loads(args.candidate.read_text())
    assert dct['research_only'] and dct['input_pins']['Q331/results.json']==hashlib.sha256(blob).hexdigest()
    assert dct['input_pins']['protocol']=='ac8bf81ac465449067295e8738f1bc436e65ed2bc18813d527c8f8ca7633b9b4'
    assert len(dct['trajectories'])==8
    lookup={r['openingAge']:r for r in rows}
    idx={(x['age'],x['radiation'],x['source']):x for x in continuous}
    max_t=max_e=max_cont=0.
    key_map={'SW_absorbed':'solar_J','out_LW':'olr_J','sensible':'conduction_J','internal_LW':'lw_internal_J'}
    for z in dct['trajectories']:
        x=z['case'];age=z['opening_age'];r=lookup[age]
        lw='transparent' if x['optics']=='transparent' else 'black'
        src=x['bank_connected'];ref=x['reference_K'];dt=x['dt_s']
        assert ref==200 and dt==300
        y=discrete_reference(r,src,lw,ref=ref,dt=float(dt))
        coarse=discrete_reference(r,src,lw)
        assert y['accepted_s']==x['accepted_elapsed_s']
        assert abs(sum(x['last_valid']['gas_masses_kg'].values())-r['totalClosingMass_kg_m2'])<1e-10
        assert all(abs(m-x['last_valid']['gas_masses_kg'][k])<1e-10 for k,m in r['closingSpeciesMass_kg_m2'].items())
        initial=x['initial'];final=x['last_valid'];fj=x['integrated_J']
        values={'advected_J':x['external_advected_J'],'bank_remaining_J':final['bank_J'],
                'air_net_storage_J':final['gas_H_J']-initial['gas_H_J'],
                'ground_net_storage_J':final['ground_H_J']-initial['ground_H_J']}
        values.update({a:fj[b] for b,a in key_map.items()})
        e=max(abs(v-y[k]) for k,v in values.items())
        t=max(abs(y['Ta']-final['air_K']),abs(y['Tg']-final['ground_K']))
        max_e=max(max_e,e);max_t=max(max_t,t)
        assert e<2e-5 and t<1e-9
        assert abs(initial['bank_J']-final['bank_J']-E_SOURCE*src)<1e-10
        assert abs(x['incident_SW_J']-x['reflected_SW_J']-fj['SW_absorbed'])<1e-5
        assert abs((final['gas_H_J']-initial['gas_H_J'])+(final['ground_H_J']-initial['ground_H_J'])+(final['bank_J']-initial['bank_J'])-x['external_advected_J']-fj['SW_absorbed']+fj['out_LW'])<1e-5
        assert abs(final['gas_H_J']-x['after_bank']['gas_H_J']-fj['sensible']-fj['internal_LW']+fj['OLR_air'])<1e-5
        assert abs(final['ground_H_J']-x['after_bank']['ground_H_J']+fj['sensible']+fj['internal_LW']+fj['OLR_ground']-fj['SW_absorbed'])<1e-5
        assert abs(fj['out_LW']-fj['OLR_air']-fj['OLR_ground'])<1e-5
        refrow=idx[age,lw,src]
        expchk=next(v for v in dct['time_step_checks'] if v['opening_age']==age and v['optics']==x['optics'] and v['connected']==src)
        gchk=next(v for v in dct['gauge_checks'] if v['opening_age']==age and v['optics']==x['optics'] and v['connected']==src)
        _,_,_,_,ha2,_=mass_ports(r,250.)
        assert abs(gchk['advected_reference_change_J']-(ha2-y['advected_J']))<1e-5
        assert gchk['max_physical_T_difference_K']<1e-9 and gchk['max_integrated_flux_difference_J']<1e-5
        if y['accepted_s']==DAY:
            assert x['status']=='complete_day' and x['blocked_step'] is None
            err=max(abs(y['Ta']-coarse['Ta']),abs(y['Tg']-coarse['Tg']))
            assert abs(err-expchk['max_final_T_change_K'])<1e-9 and err<.1
            err2=max(abs(y['Ta']-refrow['Ta']),abs(y['Tg']-refrow['Tg']))
            max_cont=max(max_cont,err2); assert err2<.1
        else:
            assert x['status']=='unsupported_domain' and x['blocked_step']['attempted_end_s']==y['accepted_s']+dt
            assert expchk['time_of_unsupported_step_s']==[coarse['accepted_s']+600,y['accepted_s']+dt]
            assert 'domain_stop_s' in refrow and 'air' in x['blocked_step']['nodes']
        trow=next(v for v in dct['conditional_necessary_radiative_balance_not_fitted'] if v['opening_age']==age and v['bank_connected']==src)
        assert abs(trow['OLR_required_given_assumed_ASR_W_m2']-refrow['required_OLR_W_if_ground_fixed'])<1e-9
        assert abs(trow['net_radiation_required_J']-trow['required_net_second_ref250_J'])<1e-5
        assert abs(trow['change_required_net_W_m2_per_K_target_ground']-CG/DAY)<1e-10
    for p in dct['paired_source_effect']:
        if p['status']=='both_full_days':
            assert abs(p['extra_air_plus_ground_energy_J']+p['extra_outgoing_energy_J']-E_SOURCE)<1e-5
        else:
            assert p['opening_age']==0 and p['optics']=='black_isothermal'
    print(f"PASS: eight discrete trajectories, 3 complete pairs; max independent candidate disagreement T={max_t:.3g} K, E={max_e:.3g} J/m². Complete dt300 vs independent 60s RK4 max T={max_cont:.6f} K. No unsupported endpoint used.")

if __name__=='__main__':
    rows=cases()
    if args.candidate is not None:
        compare_candidate([q['historicalWholeStepProjections'][i] for i in (0,-1)],rows)
    else:
        print(json.dumps(rows,indent=2))

