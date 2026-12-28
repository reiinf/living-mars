"""Reproduce observation-only diagnostics, no climate integration; stdlib Python3.10+."""
import csv, json, pathlib,math,statistics as st,sys,collections
HERE=pathlib.Path(__file__).parent
def read(n):return list(csv.DictReader((HERE/n).read_text().splitlines()))
def psI(t):return math.exp(9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t)
def psL(t):return math.exp(54.842763-6763.22/t-4.210*math.log(t)+.000367*t+math.tanh(.0415*(t-218.8))*(53.878-1331.22/t-9.44523*math.log(t)+.014025*t))
def fit(x,y):
    mx,my=st.mean(x),st.mean(y);b=sum((i-mx)*(j-my) for i,j in zip(x,y))/sum((i-mx)**2 for i in x)
    return my-b*mx,b
def run():
    hud=read('hudson-runs.csv');clay=read('chevrier-clay-runs.csv');curve=read('hudson-curve.csv')
    assert len({r['run_id'] for r in hud})==85
    assert len({r['run_id'] for r in clay})==39
    assert len(curve)==15 and all(float(curve[i]['t_plotted_s'])>float(curve[i-1]['t_plotted_s']) for i in range(1,len(curve)))
    assert collections.Counter(r['group'] for r in clay)=={'clay_development':18,'clay_thickness_holdout':13,'shallow_diagnostic':8}
    assert {(r['run_id'], r['date']) for r in hud if r['chamber']=='plastic_warm_Sept'}=={('H07-T2-17','16-Sep'),('H07-T2-18','22-Sep')}
    assert len([r for r in hud if r['group']=='cold_CO2_600'])==5
    jsc=read('chevrier-jsc-fig3.csv'); assert collections.Counter(r['thickness_m'] for r in jsc)=={'0.005':6,'0.020':3}
    assert all(264<=float(r['Ts_plot_K'])<269 and abs(float(r['J_gross_kg_m2_s'])-float(r['E_gross_mm_h'])*917/3600000)<1.4e-8 for r in jsc)
    norm=read('chevrier-jsc-fig4.csv');assert len(norm)==10 and all(float(r['E_norm_low_mm_h'])<float(r['E_norm_gross_mm_h'])<float(r['E_norm_high_mm_h']) for r in norm)
    for r in clay:assert abs(float(r['J_out_kg_m2_s'])-float(r['E_raw_mm_h'])*917/3600000)<5.1e-12
    hb={}
    for name,p in [('ice',psI),('liquid',psL)]:
        rel=[]
        for r in hud:
            ti,ta,rh,dr=map(float,[r['Tice_K'],r['Tair_K'],r['RH_pct'],r['delta_rho_kg_m3']])
            rel.append(((psI(ti)/ti-rh*.01*p(ta)/ta)/461.52-dr)/dr)
        hb[name]={'median_abs_rel':st.median(abs(x) for x in rel),'median_signed_rel':st.median(rel),'max_abs_rel':max(abs(x) for x in rel)}
    leg=[r for r in curve if float(r['target_s'])>=7200]
    _,b=fit([float(r['t_plotted_s']) for r in leg],[float(r['gross_kg']) for r in leg])
    slope=-b*1000*3600
    assert abs(slope/.287-1)<.05
    # Fixed endpoint: depth-specific t2 medians; treat missing n.d. as unscored,
    # never as zero; equal weight to thickness groups, not numbers of replicates.
    gs=collections.defaultdict(list)
    for r in clay:
        if r['t2_s']:gs[round(1000*float(r['thickness_m']))].append(float(r['t2_s'])/60)
    z=[10,15,20,30];hh=[40,50,60,75];med={l:st.median(gs[l]) for l in z+hh}
    x=[l*l for l in z];y=[med[l] for l in z]
    a=sum(i*j for i,j in zip(x,y))/sum(i*i for i in x)
    fit_a,fit_b=fit([math.log(i) for i in z],[math.log(i) for i in y])
    rows=[]
    for l in hh:
        rows.append({'L_mm':l,'n_t2':len(gs[l]),'min_m':min(gs[l]),'med_m':med[l],'max_m':max(gs[l]),'constant_pred_m':st.median(y),'L2_pred_m':a*l*l,'empirical_power_pred_m':math.exp(fit_a)*l**fit_b})
    agg={}
    for model in ['constant','L2','empirical_power']:
        v=[math.log(r[model+'_pred_m']/r['med_m']) for r in rows];agg[model]={'mean_abs_ln':st.mean(abs(j) for j in v),'signed_ln_bias':st.mean(v)}
    return {'source_counts':{'Hudson2007':len(hud),'Chevrier2008':len(clay),'Chevrier2007Fig3_external_raw_digitized':len(jsc),'Chevrier2007Fig4a_external_normalized_groups_nonindependent':len(norm),'Hudson2007Fig4_selected_within_same_experiment':len(curve)},'hudson_RH_basis_check':hb,'fig4':{'slope_from_selected_steady_g_per_h':slope,'figure_printed_steady_g_per_h':.287,'actual_last_selected_s':int(curve[-1]['t_plotted_s']),'observed_total_loss_g':float(curve[-1]['loss_since_first_kg'])*1000,'observed_2_to_22h_loss_g':(float(leg[0]['gross_kg'])-float(leg[-1]['gross_kg']))*1000,'published_area_m2':.00398,'same_day_T2_runs':['H07-T2-15','H07-T2-16']},'clay_lag':{'train_by_depth_t2_minutes':{l:med[l] for l in z},'holdout':rows,'group_equal_scores':agg,'fit_parameters_dev_only':{'L2_coeff_mins_per_mm2':a,'power_a_minutes_at_1mm':math.exp(fit_a),'power_b':fit_b},'n_missing_t2':sum(not r['t2_s'] for r in clay)},'JSC_external_200mm':{'gross_norm_mm_h':.43,'soil_only_norm_mm_h':.27,'gross_minus_control_mm_h':.43-.27,'conservative_pair_of_reported_spans_mm_h':[round((.43-.19)-(.27+.09),3),round((.43+.19)-(.27-.09),3)],'independent_scatter_quadrature_mm_h_if_appropriate':math.hypot(.19,.09)}}
if __name__=='__main__':
    s=json.dumps(run(),indent=2,sort_keys=True,allow_nan=False)+'\n';f=HERE/'observation-results.json'
    if '--check' in sys.argv:
        def approximately(a,b):
            if isinstance(a,dict):return a.keys()==b.keys() and all(approximately(a[k],b[k]) for k in a)
            if isinstance(a,list):return len(a)==len(b) and all(approximately(aa,bb) for aa,bb in zip(a,b))
            if isinstance(a,(int,float)):return math.isclose(a,b,abs_tol=1e-12,rel_tol=1e-10)
            return a==b
        assert approximately(json.loads(f.read_text()),json.loads(s));print('observation-only QA passed')
    else:f.write_text(s)
