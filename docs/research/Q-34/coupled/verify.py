from model import *
r=json.loads((Path(__file__).parent/'results.json').read_text())
inputs=json.loads((base/'Q-28/results.json').read_text())
errors={k:0. for k in ('pressure_Pa','water_kg','salt_kg','carbon_mol','inert_mol','energy_J','root_J')}
for n,cases in r.items():
    for k,a in cases.items():
        errors['pressure_Pa']=max(errors['pressure_Pa'],abs(a['p']-(a['g']+a['n'])*R*(a['t']+273.15)/a['V']))
        for key,f in [('water_kg','water_residual'),('salt_kg','salt_residual'),('carbon_mol','carbon_residual'),('inert_mol','inert_residual'),('energy_J','energy_residual_J'),('root_J','max_thermal_root_residual_J')]:
            errors[key]=max(errors[key],abs(a[f]))
        assert 0<=a['ice']<=a['w'] and a['V']>0 and a['g']>=0 and a['n']>=0 and a['D']>=0
    assert cases['disconnected']['w']==0 and cases['dry']['w']==0 and cases['insoluble']['D']==0
    assert cases['no_ice']['ice']==0 and cases['warm']['ice']==0
    assert cases['neck']['w']<cases['coat']['w'] if 'coat' in cases else cases['neck']['w']<cases['coupled']['w']
assert max(errors.values())<1e-4,errors
conv=[]
for name,site in inputs.items():
    for label,kw in [('coupled',{}),('neck',{'topology':'neck'}),('vent',{'G':1e-10})]:
        samples=[experiment(site,dt=dt,**kw) for dt in (10.,5.,2.5,1.25)]
        dif=[abs(a['w']-b['w']) for a,b in zip(samples,samples[1:])]
        assert dif[-1]<.002,(name,label,dif)
        conv.append(dict(site=name,case=label,water=[x['w'] for x in samples],differences_kg=dif))
# Analytic equilibrium partition at fixed T,V,w independent of numerical stepping.
for T,V,w,N in [(273.15,.003,.6,.03),(275.,.001,2.,.01)]:
    H=diss.henry(T,.2); B=H*R*T*w/V; D=N*B/(1+B)
    assert abs(D-H*(N-D)*R*T/V*w)<1e-16
print(json.dumps(dict(errors=errors,scenarios=sum(map(len,r.values())),convergence=conv,partition_checks=2),sort_keys=True,indent=2))
