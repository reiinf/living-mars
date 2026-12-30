"""Independent enthalpy/phase controls and step refinement."""
from phase import *
import random
r=random.Random(42)
maxE=0.;maxt=0.;maxw=0.
for j in range(120):
    # Construct physical equilibrium states, invert E without using inverse routine.
    t=-r.uniform(.6,12); C=r.uniform(2000,50000)
    sal=wt(t); liquid=r.uniform(.01,2); s=sal*liquid/(1-sal)
    i=r.uniform(.01,2); w=liquid+i
    E=C*t+liquid*C_W*t+i*(C_I*t-L)+s*C_S*t
    a=state(w,s,E,C)
    maxE=max(maxE,abs(a['E']-E));maxt=max(maxt,abs(a['t']-t));maxw=max(maxw,abs(a['ice']-i))
    assert abs(a['ice']-i)<1e-10
    assert abs(a['t']-t)<1e-10
assert abs(state(1,0,-L/2,10000)['ice']-.5)<1e-12
assert abs(state(1,0,-L/2,10000)['t'])<1e-12
assert abs(state(1,0,5000,10000)['t']-5000/14180)<1e-12
assert abs(state(1,0,-L-5000,10000)['t']+5000/12100)<1e-12
data=json.loads((Path(__file__).resolve().parents[2]/'Q-28/results.json').read_text())
ref={}
for site,d in data.items():
    ref[site]={}
    for typ,kw in [('coat',{}),('neck',{'topology':'neck'}),('sealed',{'sealed_gas':True})]:
        rows=[]
        for dt in [60.,30.,15.,7.5]:
            a=experiment(d,dt=dt,hours=1,**kw); rows.append(a['w'])
            assert abs(a['thermal_residual_J'])<1e-6 and abs(a['water_residual'])<1e-12 and abs(a['salt_residual'])<1e-12
        assert abs(rows[-1]-rows[-2])<.005
        ref[site][typ]=dict(dt_seconds=[60,30,15,7.5],water_kg=rows,last_delta=abs(rows[-1]-rows[-2]))
    dry=experiment(d,donor=False,hours=1);assert dry['w']==0 and dry['t']==-8.
    warm=experiment(d,Trock=2.415 if site=='valles' else .353,hours=1);assert warm['ice']==0
    sealed=experiment(d,sealed_gas=True,hours=4)
    assert sealed['pressure_gas_Pa']<=d['input']['p0']+d['input']['pc']+1e-7
print(json.dumps(dict(generated_states=120,max_enthalpy_error_J=maxE,max_temperature_error_K=maxt,max_ice_error_kg=maxw,analytic_pure_water=4,refinement=ref),sort_keys=True,indent=2))
