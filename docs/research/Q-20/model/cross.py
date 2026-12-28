"""Independent-clay conditional steady scores; date-excluded cumulative replay of Hudson.
Python standard library; score *measured gross* loss, not an author's fitted D.
"""
import csv,json,sys,math
from pathlib import Path
from statistics import median
import fit
from ice_front import *
def ps_liquid(T):
    return math.exp(54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T))
def clayrows(path,fraction):
    rows=[]
    for r in csv.DictReader(Path(path).read_text().splitlines()):
        P,Ti,Ta,lo,hi,L,J=map(float,[r[k] for k in ('P_nominal_Pa','Tice_plateau_K','Tair_K','RH_start_pct','RH_end_pct','thickness_m','J_out_kg_m2_s')])
        if Ti>273.16: continue  # C08-L30-r3 plateau 273.6 K exceeds the ice-domain closure; never clamp it silently.
        pa=(lo+fraction*(hi-lo))/100*ps_liquid(Ta);pi=ps_ice(Ti);xi=pi/P;xa=pa/P
        g=p_to_rho(pi,Ti)-p_to_rho(pa,Ta)
        if not (0<=xa<xi<1 and g>0): raise ValueError(f'not sublimating under these end conditions: {r["run_id"]}')
        rows.append(dict(group=f'L{L:.4f}',date=r['run_id'],run_id=r['run_id'],source_group=r['group'],P_Pa=P,T_use=(Ti+Ta)/2,
             J_kg_m2_s=J,thickness_m=L,density=g,mole_stefan=g*(math.log1p(-xa)-math.log1p(-xi))/(xi-xa),
             t2=(float(r['t2_s']) if r['t2_s'] else None),duration_s=float(r['duration_s']),xi=xi,xa=xa))
    return rows
def clays(path):
    out=[]
    for h in (1.,.5,0.):
        rows=clayrows(path,h)
        dev=[r for r in rows if r['source_group']=='clay_development'];ev=[r for r in rows if r['source_group']=='clay_thickness_holdout']
        # Same non-negative series R0 for both rivals (fit with geometry on dev, not using any test).
        for g in ('density','mole_stefan'):
            temp=[dict(r,group='warm_CO2_600',date=r['group'],chamber='steel_warm') for r in dev]
            learned=fit.apparatus(temp,g,'fixed')
            for gap,r0 in [('no_gap',0.),('dev_fit',learned)]:
                models={}
                for mo in fit.MOL[:2]:
                    m=fit.fit(dev,mo,g,r0,'fixed')
                    y=[fit.predict(r,m,g,r0,'fixed')[0] for r in ev]
                    score=fit.metrics(ev,y)
                    models[mo]={'Dref_m2_s':m['Dref_m2_s'],'score':score,'scores_by_depth':{},'rows':[]}
                    for depth in sorted(set(r['thickness_m'] for r in ev)):
                        group=[(r,p) for r,p in zip(ev,y) if r['thickness_m']==depth]
                        models[mo]['scores_by_depth'][str(depth)]=fit.metrics([a for a,_ in group],[p for _,p in group])
                    if h==1 and g=='mole_stefan' and gap=='no_gap':
                        models[mo]['rows']=[dict(run=r['run_id'],L_m=r['thickness_m'],x_base=r['xi'],x_ext=r['xa'],
                           J_obs_kg_m2_s=r['J_kg_m2_s'],J_pred_kg_m2_s=p,
                           gross_observed_stable_increment_kg_m2=(None if r['t2'] is None else r['J_kg_m2_s']*(r['duration_s']-r['t2'])),
                           gross_pred_stable_increment_kg_m2=(None if r['t2'] is None else p*(r['duration_s']-r['t2']))) for r,p in zip(ev,y)]
                out.append(dict(humidity_fraction_between_start_end=h,driver=g,gap=gap,
                    independently_learned_clay_Rext_s_m=r0,n_dev=len(dev),n_held=len(ev),models=models))
    return out
def cumulative(hud,curve):
    rows=fit.read(hud)
    pair=[r for r in rows if r['run_id'] in ('H07-T2-15','H07-T2-16')]
    dev=[r for r in rows if r['split']=='dev' and r['date']!='17-Feb']
    r0=fit.apparatus(dev,'density','fixed')
    c=[r for r in csv.DictReader(Path(curve).read_text().splitlines()) if float(r['target_s'])>=7200]
    t0=float(c[0]['t_plotted_s']);delta=float(c[-1]['t_plotted_s'])-t0
    massloss=float(c[0]['gross_kg'])-float(c[-1]['gross_kg']);A=.00398
    out=[]
    for mo in fit.MOL:
        m=fit.fit(dev,mo,'density',r0,'fixed')
        for r in pair:
            j=fit.predict(r,m,'density',r0,'fixed')[0]
            preds=[(float(v['t_plotted_s'])-t0)*j*A for v in c]
            obs=[float(c[0]['gross_kg'])-float(v['gross_kg']) for v in c]
            out.append(dict(model=mo,scenario_boundary=r['run_id'],J_kg_m2_s=j,predicted_increment_kg=preds[-1],
                 observed_increment_kg=massloss,observed_increment_kg_m2=massloss/A,
                 MAE_entire_steady_curve_g=sum(abs(pr-ob) for pr,ob in zip(preds,obs))/len(obs)*1000,
                 cumulative_kg=list(zip([int(float(c0['t_plotted_s'])) for c0 in c],obs,preds))))
    return dict(note='Replay only: two same-date boundary candidates, exact experiment ID not independently verified. Not an additional independent observation. No fit parameters use either same-date run. Does not fit first two hours.',
                nominal_area_m2=A,Rext_s_m=r0,elapsed_s=delta,n_leave_day_out_dev=len(dev),results=out)
def perturb_hud(hud):
    rows=fit.read(hud);out=[]
    # Uniform held-out-end perturbations, not Gaussian CIs; adjust published gradient by M-K difference.
    tr=[r for r in rows if r['split']=='dev'];ev=[r for r in rows if r['split']=='test_pressure']
    g='density';r0=fit.apparatus(tr,g,'fixed');ms={mo:fit.fit(tr,mo,g,r0,'fixed') for mo in fit.MOL}
    for lfactor in (.92,1.,1.08):
        for dT in (-.46,0,.46):
            rr=[]
            for r in ev:
                ti=r['Tice_K'];ds=p_to_rho(ps_ice(ti+dT),ti+dT)-p_to_rho(ps_ice(ti),ti)
                rr.append({**r,'density':r['density']+ds,'T_use':r['T_use']+dT/2,
                           'thickness_m':r['thickness_m']*lfactor})
            out.append(dict(heldout_L_factor=lfactor,heldout_Tice_offset_K=dT,group_equal_MALE={mo:fit.metrics(rr,[fit.predict(r,m,g,r0,'fixed')[0] for r in rr])['mean_abs_log'] for mo,m in ms.items()}))
    return out
def cross(obsdir):
    p=Path(obsdir);hud=p/'hudson-runs.csv'
    jsc=fit.material_dev(fit.read(hud))
    D=jsc['density']['none']['conditional_Dref_m2_s']
    T=273.;rho0=p_to_rho(ps_ice(T),T)-p_to_rho(10.,T)
    return dict(
       clay_note='Fresh within-clay calibration: 17 admissible dev of 18 (10-30mm; C08-L30-r3 mean interface 273.6 K above ice domain), 13 held-out (40-75mm); 2/5mm excluded. No Hudson constants transferred. Gross slope raw Es only. RH start/end not an interval-average measurement; end and alternatives conditional.',
       independent_jsc_raw=__import__('jsc_transfer').study(p),clay_condition_variants=clays(p/'chevrier-clay-runs.csv'),
       clay_excluded={'C08-L30-r3':'Measured plateau 273.6 K; phase/thermometry ambiguous; excluded from all rivals, never reclassified as liquid.'},
       JSC07_conditional=dict(note='Same nominal JSC, different chamber; counterfactual at normalized citation conditions, not predictions on raw measured gradients. Dry JSC transfer, zero Rext, constant calibrated D. Cannot assign total 20cm pan loss to the basal ice.',Ddev_m2_s=D,normalized_T_K=T,normalized_pw_Pa=10.,
         expository_ice_J_mm_h={str(l):rho0*D/l*3600000/RHO_ICE for l in (.05,.1,.2)},tabulated_200mm_gross_mm_h=.43,tabulated_200mm_regolith_no_ice_mm_h=.27),
       same_day_curve_replay=cumulative(hud,p/'hudson-curve.csv'),heldout_measurement_sensitivity_not_CI=perturb_hud(hud))
if __name__=='__main__':print(json.dumps(cross(sys.argv[1] if len(sys.argv)>1 else Path(__file__).parent.parent/'observations'),indent=2,allow_nan=False))
