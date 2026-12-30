import json, math, pathlib
root=pathlib.Path(__file__).resolve().parents[2]
q=json.loads((root/'Q-32/dissolution/results.json').read_text())
R=8.314462618
# Q24 empirical.mjs, coefficients of measured Harned-Davis solubility fit:
# log10(Kmolal/atm) = A/T - D + C*T.
series=[(0,2385.73,.0152642),(.2,2347.16,.0149259),(.5,2309.6,.0146492),(1,2195.84,.013605),(2,1912.43,.0108268),(3,1622.96,.007877)]
def h(T,m):
    assert 273.15<=T<=323.15 and 0<=m<=3
    d=lambda a,c:-R*math.log(10)*(a-c*T*T)
    for i,(mr,a,c) in enumerate(series):
        if mr>=m:
            if mr==m:return d(a,c)
            ml,al,cl=series[i-1]
            f=(m-ml)/(mr-ml)
            return (1-f)*d(al,cl)+f*d(a,c)
rows={}
for site,v in q.items():
    c=v['input']; m=v['s']/v['w']/.05844277; T=v['T']
    trial=v['trials']['3600/0/equilibrium']; N=trial['total_C_mol']
    DH=h(T,m)
    # cap on pressure during positive influx according to Q28 driving pressure
    V=c['gas']; xmax=min(V,c['donor'])
    def D(x):return c['p0']+c['pc']+c['inlet']+c['rho']*c['gravity']*((c['donor']-x)/c['donor_area']+c['cosine']*x/(c['A']*c['theta']))
    Pmax=max(D(0),D(xmax))
    Wmax=Pmax*xmax
    Qmax=25000*N
    rows[site]=dict(T_K=T,initial_m=m,deltaH_J_mol=DH,deltaU_J_mol_ideal_approx=DH+R*T,total_CO2_mol=N,
        warm_1h_aq_CO2_mol=trial['aq_pore_CO2_mol'],warm_1h_heat_J=-DH*trial['aq_pore_CO2_mol'],
        full_molecular_heat_at_25kJ_J=Qmax,full_heat_equivalent_ice_kg=Qmax/334000,
        full_heat_equivalent_rock_K=Qmax/30000,full_heat_equivalent_ice_kg_at_35kJ=N*35000/334000,
        inflow_drive_Pmax_Pa=Pmax,inflow_work_bound_J=Wmax,
        inflow_work_ice_equivalent_kg=Wmax/334000)
ref=(-4720*4.184,40*4.184)
out=dict(sites=rows,calorimetry=dict(Berg_Vanderzee_1978_J_mol=ref[0],uncertainty_J_mol=ref[1],warm_pure_calc_J_mol=h(298.15,0),absolute_difference_J_mol=abs(h(298.15,0)-ref[0])),
    warm_domain_bounds=dict(T_K=[273.15,275.566],NaCl_m=[0,3],deltaH_min=min(h(t,m) for t in (273.15,275.566) for m,_,_ in series),deltaH_max=max(h(t,m) for t in (273.15,275.566) for m,_,_ in series)))
print(json.dumps(out,indent=2))
