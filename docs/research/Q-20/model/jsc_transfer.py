"""Zero-recalibration transfer of Hudson JSC development to actual Arkansas Fig.3.
All nine fully distinguishable 5/20mm observations above the preselected temperature.
Returns conditional comparisons, not measured ice-interface/humidity values.
"""
import csv,itertools,math
from pathlib import Path
import fit
from ice_front import ps_ice,p_to_rho
def study(obsdir):
    root=Path(obsdir);dev=[r for r in fit.read(root/'hudson-runs.csv') if r['split']=='dev_JSC']
    with (root/'chevrier-jsc-fig3.csv').open() as f:raw=list(csv.DictReader(f))
    def score(p,humidity,offset,driver):
        # MEASURED here: source net mass-loss slope, substrate name, L and plotted T.
        # ASSUMED for the operator: plotted T = ice-interface T, gas T is ice T + offset;
        # chamber-aggregate p is NOT an observed per-run value.
        ev=[]
        for r in raw:
            t=float(r['Ts_plot_K']);ta=t+offset;pi=ps_ice(t);xi=pi/p;xa=humidity/p
            if not (0<=xa<xi<1):raise ValueError('bad boundary')
            z=p_to_rho(pi,t)-p_to_rho(humidity,ta)
            fac=(math.log1p(-xa)-math.log1p(-xi))/(xi-xa)
            ev.append(dict(group='mm_'+str(round(float(r['thickness_m'])*1000)),date=r['run_id'],run_id=r['run_id'],
                  P_Pa=p,T_use=(t+ta)/2,xi=xi,xa=xa,density=z,mole_stefan=z*fac,
                  thickness_m=float(r['thickness_m']),J_kg_m2_s=float(r['J_gross_kg_m2_s'])))
        models={}
        # No blind fit, no imported bead-pore radii or external gap. The fixed/fixed
        # comparison uses a JSC-specific constant D vs coeff; F is a no-extra-parameter control only.
        for mode in ('C0_reference_L','C1_constant_D','F_molecular'):
            m=fit.fit(dev,mode,driver,0.,'none');yp=[fit.predict(r,m,driver,0.,'none')[0] for r in ev]
            models[mode]=dict(development_Dref_m2_s=m['Dref_m2_s'],all_depth_equal=fit.metrics(ev,yp),depth={},rows=[])
            for label in sorted({r['group'] for r in ev}):
                sp=[(r,y) for r,y in zip(ev,yp) if r['group']==label]
                models[mode]['depth'][label]=fit.metrics([i for i,_ in sp],[y for _,y in sp])
            if (p,humidity,offset,driver)==(725,37,0,'density'):
                models[mode]['rows']=[dict(run=r['run_id'],observed_kg_m2_s=r['J_kg_m2_s'],conditional_gross_pred_kg_m2_s=y,
                    x_ice_if_measured_T_is_interface=r['xi'],x_ambient_if_aggregate_p_applies=r['xa']) for r,y in zip(ev,yp)]
        return dict(total_chamber_P_scenario_Pa=p,water_pressure_scenario_Pa=humidity,gas_minus_ice_scenario_K=offset,gradient=driver,models=models)
    base=score(725,37,0,'density')
    cases=[score(p,r,s,d) for p,r,s,d in itertools.product((650,800),(31.5,42.5),(-3,3),('density','mole_stefan'))]
    return dict(note='Cross-lab material transfer, no Arkansas fitting. Nine Fig.3 raw gross slopes, same JSC name, two depths. No per-run air/humidity or verified Ts at ice; P aggregates and wetting/desorption/packing differ; intervals not statistical uncertainty. Pi(Ts)/P substantial. No Arkansas bare-pan resistance measured here.',
        nominal=base,envelope={m:dict(MALE_min=min(c['models'][m]['all_depth_equal']['mean_abs_log'] for c in cases),
                                 MALE_max=max(c['models'][m]['all_depth_equal']['mean_abs_log'] for c in cases)) for m in base['models']},
        # Full scenario assumptions, no per-run tuning.
        alternatives=[{**{k:c[k] for k in ('total_chamber_P_scenario_Pa','water_pressure_scenario_Pa','gas_minus_ice_scenario_K','gradient')},
         'group_MALE':{m:o['all_depth_equal']['mean_abs_log'] for m,o in c['models'].items()}} for c in cases],
        conditioning_note='Reference gas-ice temperature difference zero, stress +/-3 K is an analyst choice; ambiguity in whether the plotted sample T is the ice-interface T cannot be bounded from these rows. Laboratory spans not transferable to sites.')
