from solver import *
from dataclasses import replace
from scipy.integrate import solve_ivp
import json, random
from pathlib import Path
p=Path(__file__).parent
r=json.loads((p/'results.json').read_text())
# Independent pressure-state integration, transformed sqrt(time), positive initial slope.
def oracle(c,t):
    def f(u,s):
        z,p=s
        v=c.A*c.theta*z
        if u==0: z_u=sqrt(2*c.k*c.drive(0)/(c.mu*c.theta))
        elif z<=0: z_u=0
        else: z_u=2*u*c.k*max(0,c.drive(v)+c.p0-p)/(c.mu*c.theta*z)
        return z_u,(p*c.A*c.theta*z_u-2*u*c.G*(p-c.p0)*(p+c.p0))/(c.gas-v)
    u0=1e-7; z0=u0*sqrt(2*c.k*c.drive(0)/(c.mu*c.theta)); p0=c.p0*c.gas/(c.gas-c.A*c.theta*z0)
    res=solve_ivp(f,[u0,sqrt(t)],[z0,p0],method='Radau',rtol=1e-10,atol=[1e-13,1e-7])
    assert res.success
    return c.A*c.theta*res.y[0,-1],res.y[1,-1]
max_v=max_p=0; cases=0
for site,row in r.items():
    c=Column(**row['input'])
    for sec,records in row['sweep'].items():
        assert all(a['water']<=b['water']+2e-6 for a,b in zip(records,records[1:]))
        for s in records:
            assert abs(s['water']+s['donor_water']-row['w'])<1e-12
            assert abs(s['salt']+s['donor_salt']-row['s'])<1e-12
            assert abs(s['gas_fraction']+s['vented_fraction']-1)<1e-14
            assert 0<=s['volume']<=c.cap+1e-12
            assert s['pressure']>=c.p0*(1-1e-5)
        assert abs(records[0]['water']-row['sealed_bound_water'])<1e-6
    assert abs(row['sweep']['3600'][-1]['water']-row['q26_water_1h'])<1e-6
    for G in [0,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8]:
        for t in (60,600,3600):
            q=replace(c,G=G); s=simulate(q,t); v,pg=oracle(q,t); cases+=1
            max_v=max(max_v,abs(s['volume']-v));max_p=max(max_p,abs(s['pressure']-pg))
    assert simulate(c,0)['volume']==0
    assert simulate(replace(c,connected=False),3600)['volume']==0
    assert simulate(replace(c,k=0),3600)['volume']==0
    assert simulate(replace(c,donor=0),3600)['volume']==0
    # finite small donor, positive residual gas -> terminal cap conservative
    d=replace(c,donor=1e-5,G=1e-8)
    a=simulate(d,3600);assert abs(a['volume']-d.donor)<1e-12
assert max_v<2e-9 and max_p<.1,(max_v,max_p)
# Exact horizontal constant capillary sealed asymptote, and exact vented z²
c=Column(A=.1,theta=.3,depth=.1,donor=.003,donor_area=1,gas=.004,p0=10000,rho=1000,mu=.001,k=1e-13,pc=1000,gravity=0,cosine=0,G=0)
assert abs(sealed_bound(c)-.004*1000/11000)<1e-14
s=simulate(c,100,'vented')
assert abs(s['volume']-.1*.3*sqrt(2*c.k*c.pc*100/(c.mu*c.theta)))<1e-10
print(json.dumps(dict(pressure_state_oracle_cases=cases,max_volume_error_m3=max_v,max_pressure_error_pa=max_p,exact_controls="sealed equilibrium, vented z², Q26, finite water and gas ledgers, monotonic conductance, no movement, finite donor"),indent=2))
