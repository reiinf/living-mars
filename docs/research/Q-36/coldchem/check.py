"""Static Q34 endpoint diagnostics; not coupled simulation or a cold fit."""
import json, math
from pathlib import Path
base=Path(__file__).resolve().parents[2]
obs=json.loads((base/'Q-24/sources/observations.json').read_text())['bailey2018_rows']
src=json.loads((base/'Q-34/coupled/results.json').read_text())
MW=.05844277; R=8.31446261815324; ATM=101325.
pmax=max(x[2] for x in obs)*ATM/1e6
pmin=min(x[2] for x in obs)*ATM/1e6
# Warm Q32 fit at exactly 0 C, not a cold fit.
rows=[[0,2385.73,14.0184,.0152642],[.2,2347.16,13.8090,.0149259],[.5,2309.60,13.6316,.0146492],[1,2195.84,12.9875,.0136050],[2,1912.43,11.2968,.0108268],[3,1622.96,9.5253,.0078770]]
def H0(m):
    t=273.15
    a,b=next((a,b) for a,b in zip(rows,rows[1:]) if a[0]<=m<=b[0])
    x=(m-a[0])/(b[0]-a[0])
    log=lambda r:r[1]/t-r[2]+r[3]*t
    return 10**((1-x)*log(a)+x*log(b))/ATM
out={'bailey_pCO2_Pa':[pmin,pmax],'cold_wet_endpoints':{},'fixed_endpoint_sensitivity':{},'slab_hypothetical':{}}
for site, cases in src.items():
    out['cold_wet_endpoints'][site]={}
    for name,q in cases.items():
        if q['t']>=0 or q['liquid']<=0:continue
        m=q['s']/q['liquid']/MW
        out['cold_wet_endpoints'][site][name]={'T_C':q['t'],'m':m,'pCO2_Pa':q['pC'],'relative_to_Bailey_max':q['pC']/pmax,'ice_kg':q['ice']}
    q=cases['coupled']; m=q['s']/q['liquid']/MW
    B=H0(m)*R*(273.15+q['t'])*q['liquid']/q['V']
    C=q['C0']-q['vent_CO2']; H_eq=B/(1+B)
    target=H_eq*(-math.expm1(-.001*3600))
    fits=[]
    for mult in [.5,1,2,4]:
        E=mult*B/(1+mult*B)
        lam=-math.log1p(-target/E)/3600 if E>target else None
        fits.append({'H_multiplier':mult,'equilibrium_mol':C*E,'lambda_matching_static_1h_s-1':lam})
    out['fixed_endpoint_sensitivity'][site]={'C_available_mol':C,'B_warm_clamped':B,'Q34_real_dynamic_mol':q['D'],'static_target_mol':C*target,'H_lambda_family':fits,
       'illustrative_initial_alkalinity_mol_eq_per_kg':[{'TA':A,'TA_charge_inventory_mol_eq':A*q['liquid']} for A in [0,.001,.005,.01]]}
# Hypothetical D, not fitted. One-sided slab with constant surface concentration and reflecting back.
for D in [.5e-9,1e-9,2e-9]:
    out['slab_hypothetical'][str(D)]=[]
    for L in [.001,.003,.01,.03]:
        F=1-8/math.pi**2*sum(math.exp(-(2*n+1)**2*math.pi**2*D*3600/(4*L**2))/(2*n+1)**2 for n in range(500))
        out['slab_hypothetical'][str(D)].append({'L_m':L,'fraction_of_constant_boundary_saturation':F,'mode1_rate_s-1':math.pi**2*D/(4*L**2)})
assert all(v['relative_to_Bailey_max']>1 for d in out['cold_wet_endpoints'].values() for v in d.values())
assert all(0<=i['fraction_of_constant_boundary_saturation']<=1 for d in out['slab_hypothetical'].values() for i in d)
print(json.dumps(out,indent=2,sort_keys=True))
