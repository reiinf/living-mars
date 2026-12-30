import json,math
from pathlib import Path
import numpy as np
x=json.loads(Path(__file__).with_name('results.json').read_text())
g,R,cp=3.71,188.9,735.
# Separate quadrature oracle from closed analytic pressure-weighting formula
# y = height above each local surface; integral to 40 H.
err_mass=err_energy=err_rest=0.
for d in x['hydro']:
 T,z=np.array(d['T']),np.array(d['surface_z'])
 H=R*T/g
 rho=np.array(d['balanced_surface_pa'])/(R*T)
 init=np.array(d['initial_surface_pa'])/(R*T)
 u=np.linspace(0,40,400001)
 y=u[None,:]*H[:,None]
 rhos=rho[:,None]*np.exp(-u); old=init[:,None]*np.exp(-u)
 dm=np.trapezoid(rhos-old,y,axis=1)
 en=np.trapezoid((rhos-old)*((cp-R)*T[:,None]+g*(y+z[:,None])),y,axis=1)
 err_mass=max(err_mass,float(np.max(abs(dm-d['delta_mass_kg_m2']))))
 err_energy=max(err_energy,abs(sum(en)-d['external_heat_or_work_if_fixed_T']))
 rest=np.array(d['balanced_surface_pa'])*np.exp(-(d['reference_z']-z)/H)
 err_rest=max(err_rest,abs(rest[0]-rest[1]))
 assert abs(sum(dm))<1e-8
assert err_mass<1e-6 and err_energy<.01 and err_rest<1e-9
# Isothermal rest at constant T, unequal topography. Common-height pressure equal at all overlapping heights.
T=210;H=R*T/g; z0,z1=0,2000
s=np.array([1,math.exp(z0/H-z1/H)])
# actually p_surface increases/decreases with z; p0/p1=exp((z1-z0)/H)
s=np.array([1,math.exp(-2000/H)]);p=1272*s/s.sum()
for h in (2000,3000,6000,10000):
 q=p*np.exp(-(h-np.array([z0,z1]))/H)
 assert abs(q[0]-q[1])<1e-9
assert x['heldout']['rmse_pct']['fixed_volume']>10*x['heldout']['rmse_pct']['fixed_mass']
print(json.dumps(dict(max_mass_integral_error_kg_m2=err_mass,max_energy_integral_error_J_m2=err_energy,max_reference_pressure_error_pa=err_rest,isothermal_rest_surface_pa=p.tolist()),indent=2))
