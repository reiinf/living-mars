from model import *
from dataclasses import replace
from scipy.integrate import quad
from scipy.optimize import brentq
from solver import simulate
import json
p=Path(__file__).parent
d=json.loads((p/'results.json').read_text())
err={'carbon_mol':0.,'inert_mol':0.,'water_kg':0.,'salt_kg':0.,'Q28_insoluble_volume_m3':0.,'sealed_equilibrium_quad_volume_m3':0.,'rapid_kinetic_volume_m3':0.}
n=0
for site,r in d.items():
 c=Column(**r['input']);T,w,s,y=[r[x] for x in ('T','w','s','CO2_mole_fraction')]
 N=c.p0*c.gas/(R*T)
 for v in [*r['trials'].values(),r['preloaded_donor_10pct']]:
    n+=1
    assert min(v[k] for k in ['gasCO2_mol','gasInert_mol','aq_pore_CO2_mol','aq_donor_CO2_mol','ventCO2_mol','ventInert_mol'])>=-1e-10
    assert 0<=v['volume_m3']<=c.cap+1e-12
    for k,val in {'carbon_mol':v['residual_C_mol'],'inert_mol':v['residual_inert_mol'],'water_kg':w-v['water_kg']-v['donor_water_kg'],'salt_kg':s-v['salt_kg']-v['donor_salt_kg']}.items():err[k]=max(err[k],abs(val))
 for seconds in (3600,86400):
    for G in (0,1e-11,1e-10,1e-9):
      q=simulate(replace(c,G=G),seconds)
      v=r['trials'][f'{seconds}/{G}/0']
      err['Q28_insoluble_volume_m3']=max(err['Q28_insoluble_volume_m3'],abs(v['volume_m3']-q['volume']))
 H=henry(T,s/w/.05844277)
 def pressure(v):
    # independent equilibrium pressure directly from gas+aqueous storage coefficients
    return (1-y)*N*R*T/(c.gas-v)+y*N/( (c.gas-v)/(R*T)+H*w*v/c.donor)
 def drive(v):
    return c.p0+c.drive(v)-pressure(v)
 bound=brentq(drive,0,c.gas*(1-1e-7),xtol=1e-16)
 const=c.mu/(c.k*c.A*c.A*c.theta)
 def time(v):return quad(lambda u: const*u/drive(u),0,v,epsabs=1e-8)[0]
 expected=brentq(lambda v:time(v)-3600,0,bound*(1-1e-8),xtol=1e-15)
 actual=r['trials']['3600/0/equilibrium']['volume_m3']
 err['sealed_equilibrium_quad_volume_m3']=max(err['sealed_equilibrium_quad_volume_m3'],abs(expected-actual))
 rapid=solve(c,T,w,s,y,3600,100.)
 err['rapid_kinetic_volume_m3']=max(err['rapid_kinetic_volume_m3'],abs(rapid['volume_m3']-actual))
 assert abs(bound*w/c.donor-r['eq_sealed_bound_water_kg'])<1e-8
 for t in (0,3600):
    a=solve(replace(c,connected=False),T,w,s,y,t,'equilibrium')
    assert a['volume_m3']==a['aq_pore_CO2_mol']==0
 assert solve(c,T,w,s,y,0,1e-3)['volume_m3']==0
# Unsupported domain, invalid inputs
for T,m in [(272,1),(324,.1),(275,3.01)]:
 try:henry(T,m);raise AssertionError
 except ValueError:pass
assert max(err[k] for k in ['carbon_mol','inert_mol','water_kg','salt_kg'])<1e-10,err
assert err['Q28_insoluble_volume_m3']<1e-8,err
assert err['sealed_equilibrium_quad_volume_m3']<1e-8,err
assert err['rapid_kinetic_volume_m3']<1e-7,err
print(json.dumps({'scenario_ledgers':n,'Q28_comparisons':16,'sealed_equilibrium_independent_quadratures':2,'rapid_limit_comparisons':2,'max_errors':err},indent=2,sort_keys=True))
