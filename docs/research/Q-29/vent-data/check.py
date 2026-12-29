"""Audit printed Culligan geometry against independent saturated conductivity.
Incompressible Poiseuille coefficient C [m3/(Pa s)]; compressible outlet volume flux
Q=(C/2p0)*(p_in**2-p0**2). No coefficient fitted to test observations.
"""
import json, math
from pathlib import Path
src=json.loads(Path(__file__).with_name('observations.json').read_text())
geo=src['geometry']
A=math.pi*geo['column_inner_diameter_m']**2/4
L=geo['tube_length_m']
mu=1.81e-5 # assumed 20C room air; not measured in experiment
rho=1000.; g=9.81;p0=101325.
ks=src['independent_Ks_m_s']['central']
Qks=A*ks
def calc(d,h):
    C=math.pi*d**4/(128*mu*L)
    dp=rho*g*h
    q=C*dp*(1+dp/(2*p0))
    ratio=Qks/q
    reqdp=p0*math.expm1(.5*math.log1p(2*Qks/(C*p0)))
    dmin=d*ratio**.25
    return dict(ID_m=d,C_m3_Pa_s=C,pressure_head_m=h,vented_Q_m3_s=q,water_flux_equivalent_m_s=q/A,needed_to_vent_Ks_q_ratio=ratio,diameter_needed_for_Ks_m=dmin,required_head_for_Ks_m=reqdp/(rho*g))
rows=[]
for r in src['heldout']:
 d=r['tube_ID_m'];h=r['background_head_strict_upper_m']
 rows.append({'observed_bound':r,'as_printed':calc(d,h),'hypothetical_10x_not_measured':calc(d*10,h),'printed_at_training_bubble_upper':calc(d,0.060)})
# A plateau head is only an outlet flux bound, not a simultaneous saturated measurement.
res=dict(assume_mu_air_Pa_s=mu,assume_p0_Pa=p0,assume_water_density_kg_m3=rho,gravity_m_s2=g,area_m2=A,independent_Ks_m_s=ks,Ks_column_Q_m3_s=Qks,narrow_bubble=calc(src['training']['tube_ID_m'],src['training']['bubbling_head_m']),heldout=rows)
assert all(x['as_printed']['needed_to_vent_Ks_q_ratio']>1000 for x in rows)
assert all(x['hypothetical_10x_not_measured']['needed_to_vent_Ks_q_ratio']<1 for x in rows)
# exact fourth-power scaling at fixed pressure
assert all(abs(x['hypothetical_10x_not_measured']['vented_Q_m3_s']/x['as_printed']['vented_Q_m3_s']-10000)<1e-8 for x in rows)
print(json.dumps(res,indent=2,sort_keys=True))
