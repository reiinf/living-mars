#!/usr/bin/env python3
"""Finite-volume independent test of a bounded thermal-contact thought experiment."""
import json
from math import sqrt, pi, exp
from pathlib import Path

V=0.02
DT=8.0
LF=334000.0
TIMES=[300.,3600.,14400.,86400.]
# Directly measured properties with explicitly specified interpretation.
CASES={
 'Q34_Cv_with_InSight_k': (.039,1.5e6),
 'InSight_k_plus_diurnal_alpha': (.039,.039/3.93e-8),
 'InSight_k_plus_Grott_density_cp': (.039,1211*630),
 'Phoenix_TECP_overburden': (.085,1.05e6),
 'hypothetical_conductive_matrix': (1.,1.5e6),
}

def slab_fraction(alpha,t,L):
    if t==0: return 0.
    return 1.-sum(8./(pi*pi*(2*n+1)**2)*exp(-alpha*t*((n+.5)*pi/L)**2) for n in range(500))

def result(k,cv,L,t):
    alpha=k/cv; area=V/L; C=V*cv
    eff=C*slab_fraction(alpha,t,L)
    semi=2*area*sqrt(k*cv)*sqrt(t/pi)
    energy=eff*DT
    assert -1e-8<=eff<=min(C,semi)+1e-7
    return {'seconds':t,'fraction_total':eff/C,'C_eff_J_K':eff,'C_semi_bound_J_K':semi,
            'energy_J':energy,'pure_water_frozen_kg':energy/LF,'sqrt_alpha_t_m':sqrt(alpha*t)}

# Explicit conservative finite volume, cell-center temperatures normalized to a 1 K boundary step.
def finite_volume(k,cv,L,N,times):
    dx=L/N; A=V/L; cap=cv*A*dx; g=k*A/dx
    # Top face at half-cell: stable for ratio <= 1/3; bottom insulated.
    dt_limit=.30*cap/g; u=[0.]*N; prev=0.; ledger=0.; rows=[]
    for t in times:
        steps=max(1,int((t-prev)/dt_limit)+1); dt=(t-prev)/steps
        for _ in range(steps):
            q0=2*g*(1-u[0]); flux=[q0]+[g*(u[i]-u[i+1]) for i in range(N-1)]+[0.]
            u=[u[i]+dt*(flux[i]-flux[i+1])/cap for i in range(N)]
            ledger+=dt*q0
        actual=sum(u)*cap; expected=result(k,cv,L,t)['C_eff_J_K']
        rows.append({'seconds':t,'C_numeric_J_K':actual,'C_analytic_J_K':expected,
            'relative_analytic_error':abs(actual-expected)/expected,'ledger_error_J_per_K':abs(actual-ledger)})
        assert max(u)<=1.+1e-12 and min(u)>=-1e-12
        assert abs(actual-ledger)<1e-6
        prev=t
    return rows

def main():
    out={'volume_m3':V,'initial_to_face_delta_K':DT,'pure_water_latent_J_kg':LF,'cases':{},'geometry_sensitivity':{},'convergence':{}}
    for name,(k,cv) in CASES.items():
        out['cases'][name]={'k_W_mK':k,'Cv_J_m3K':cv,'alpha_m2_s':k/cv,'I_J_m2_K_sqrt_s':sqrt(k*cv),'C_total_J_K':cv*V,
                            'one_face_L_0p1m':[result(k,cv,.1,t) for t in TIMES]}
    k,cv=CASES['InSight_k_plus_diurnal_alpha']
    for L in [.1,.03,.01,.001]:
        out['geometry_sensitivity'][str(L)]={'area_m2':V/L,'rows':[result(k,cv,L,t) for t in TIMES]}
    for N in [20,40,80]:
        out['convergence'][str(N)]=finite_volume(k,cv,.1,N,TIMES)
    assert max(r['relative_analytic_error'] for r in out['convergence']['80'])<.01
    for i in range(len(TIMES)):
        assert out['convergence']['80'][i]['relative_analytic_error']<out['convergence']['20'][i]['relative_analytic_error']
    # Compare independent temperature-wave diffusivity fit with prediction using original density inversion & assumed cp.
    predicted=.039/(1211*630)
    out['separate_InSight_diffusivity_check']={'Grott_k_density_assumed_cp_alpha':predicted,'Spohn_diurnal_fit_alpha':3.93e-8,'Spohn_diurnal_sigma_alpha':.39e-8,
      'Spohn_annual_fit_alpha':3.63e-8,'Spohn_annual_sigma_alpha':.53e-8,'central_prediction_diurnal_ratio':predicted/3.93e-8,'same_mission_different_method_not_independent_site':True}
    Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
    for name,case in out['cases'].items():
        print(name, [(r['seconds'],round(r['C_eff_J_K']/1000,3),round(r['pure_water_frozen_kg'],4)) for r in case['one_face_L_0p1m']])
    print('max errors', {n:max(r['relative_analytic_error'] for r in rows) for n,rows in out['convergence'].items()})
if __name__=='__main__': main()
