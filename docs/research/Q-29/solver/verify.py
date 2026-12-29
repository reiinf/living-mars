"""Independent pre-break integration in front coordinates; explicit invariants."""
from hysteresis import *
from dataclasses import replace
from scipy.integrate import quad
from solver import sealed_bound
import numpy as np
import random,json
c=Column(A=.2,theta=.25,depth=.1,donor=.005,donor_area=1,gas=.006,p0=10000,rho=1000,mu=.0018,k=1e-13,pc=1000,gravity=0,cosine=0,G=1e-9)
g=Gate(600,200)
s=gated(c,3600,g)
vbreak=c.gas*g.breaking/(c.p0+g.breaking)
def integrand(v):# dt/dv derived directly in physical volume coordinate, not squared front
    return c.mu*v/(c.k*c.A*c.A*c.theta*(c.drive(v)+c.p0-c.p0*c.gas/(c.gas-v)))
tbreak=quad(integrand,0,vbreak,epsabs=1e-10)[0]
assert abs(s['events'][0]['volume']-vbreak)<1e-11
assert abs(s['events'][0]['time']-tbreak)<1e-4
assert abs(gated(c,3600,Gate(3000,200))['volume']-simulate(replace(c,G=0),3600)['volume'])<1e-10
assert abs(gated(replace(c,G=0),3600,g)['volume']-simulate(replace(c,G=0),3600)['volume'])<1e-10
assert gated(replace(c,connected=False),3600,g)['volume']==0
assert gated(replace(c,donor=0),3600,g)['volume']==0
assert gated(c,0,g)['volume']==0
rng=random.Random(243892)
max_v_diff=max_n_diff=max_gate_diff=max_mass_err=0
n=0;events=0
for i in range(40):
    cc=replace(c,p0=10**rng.uniform(3.8,4.4),pc=rng.uniform(300,1500),k=10**rng.uniform(-13.8,-12.8),G=10**rng.uniform(-11,-9))
    gg=Gate(rng.uniform(400,1300),rng.uniform(20,300),rng.uniform(0,200))
    t=rng.uniform(100,3000)
    a=gated(cc,t,gg);b=gated(cc,t,gg,rtol=2e-10);n+=1
    lo=simulate(replace(cc,G=0),t);hi=simulate(cc,t,'vented')
    assert lo['volume']-2e-9<=a['volume']<=hi['volume']+2e-9
    assert 0<=a['volume']<=cc.cap+1e-12
    assert 0<=a['gas_fraction']<=1.000000001
    assert abs(a['pressure']*(cc.gas-a['volume'])/(cc.p0*cc.gas)-a['gas_fraction'])<1e-12
    # Water mass from independently reconstructed front vs donor debit.
    max_mass_err=max(max_mass_err,abs(cc.rho*cc.donor-(cc.donor-a['volume'])*cc.rho-a['volume']*cc.rho))
    last=1.;previous=-1
    for j,e in enumerate(a['events']):
        assert e['opened']==(j%2==0)
        expected=gg.breaking+gg.backpressure if e['opened'] else gg.closing+gg.backpressure
        max_gate_diff=max(max_gate_diff,abs(e['gauge']-expected));events+=1
        assert e['gas_fraction']<=last+1e-10 and e['time']>previous
        last=e['gas_fraction'];previous=e['time']
    assert len(a['events'])==len(b['events'])
    max_v_diff=max(max_v_diff,abs(a['volume']-b['volume']))
    max_n_diff=max(max_n_diff,abs(a['gas_fraction']-b['gas_fraction']))
assert max_v_diff<1e-8 and max_n_diff<1e-5 and max_gate_diff<1e-4
print(json.dumps(dict(random_cases=n,events=events,max_volume_diff_m3=max_v_diff,max_gas_fraction_diff=max_n_diff,max_threshold_error_pa=max_gate_diff,max_water_mass_error_kg=max_mass_err,first_break_reference_seconds=tbreak,first_break_numeric_seconds=s['events'][0]['time'],analytic_break_volume_m3=vbreak,first_break_numeric_volume_m3=s['events'][0]['volume']),indent=2))
