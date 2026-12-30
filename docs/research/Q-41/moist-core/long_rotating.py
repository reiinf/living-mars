"""One actual sol on 320 cells: rotating humid perturbation, finite closed stock.
The frozen comparison uses identical conserved starting state, not same final
phase or forced temperature. Not a multisol or observational validation.
"""
from coupled import *
import json
m=Mesh(2);p=Parameters();a=m.area;U=20.;SOL=88775.
all_rows=[]
for T in (195.,188.):
    # Dry equilibrium geometry, then match the original integrated pressure field
    # despite spatially varying all-vapour composition. No energy/water addition.
    b=balanced.equilibrium(m,p,U,T);s,u,td,P0=balanced.vars(b,p)
    w=.005+.004*m.xyz[:,0];tm=P0/(p.R*(s-w)+p.Rv*w)
    q=state(s,tm,w,w,m,p,u)
    assert np.max(abs(quantities(q,p)[3]-P0))/max(P0)<1e-14
    rows=[]
    for active in (True,False):
        out,l=run(q,m,p,SOL,active=active);s1,u1,T1,PI,w1,v1,d,i,C,R=quantities(out,p)
        wind=float(np.sqrt(a@np.sum((u1-u)**2,axis=1)/a.sum()))
        assert max(abs(l[k]) for k in ('total_relative','water_relative','dry_relative','energy_relative_residual','vapour_budget_relative','axial_characteristic_relative_residual'))<1e-10
        rows.append(dict(active=active,cells=m.n,seconds=SOL,wind_RMS_vs_initial_m_s=wind,final_T_range_K=[float(T1.min()),float(T1.max())],final_ice_kg_m2=float(a@i/a.sum()),surface_equivalent_pressure_range_Pa=[float(p.g*s1.min()),float(p.g*s1.max())],ledger=l))
    assert rows[1]['final_ice_kg_m2']==0
    initial_ice=float(a@(q[:,5]-phase(q,p)[:,6])/a.sum())
    all_rows.append(dict(base_T_K=T,mean_water_kg_m2=float(a@w/a.sum()),initial_sigma_range=[float(s.min()),float(s.max())],initial_T_range=[float(tm.min()),float(tm.max())],initial_ice_after_projection=initial_ice,cases=rows))
assert all_rows[1]['cases'][0]['final_ice_kg_m2']>0
print(json.dumps(dict(cases=all_rows),indent=2))
