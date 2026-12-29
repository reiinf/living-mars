import json
from dataclasses import replace,asdict
from hysteresis import *
from solver import sealed_bound
base=Path(__file__).resolve().parents[2]
def compress(x):
    y={k:v for k,v in x.items() if k!='events'}
    if 'events' in x:y.update(events=len(x['events']),first=x['events'][:2],last=x['events'][-2:])
    return y
# Conditional controlled experiment: same column and forcing, only named alternative path models.
# No laboratory calibration; differential hydrostatic barrier after wetting is a sensitivity axis.
def bundle(c,gate,t):
    y={m:simulate(c,t,m) for m in ['finite','vented']}
    y['sealed']=simulate(replace(c,G=0),t)
    y['gate']=gated(c,t,gate)
    for x in y.values():
        x['receiver_solution_kg']=x['volume']*c.rho
        x['donor_solution_kg']=(c.donor-x['volume'])*c.rho
    return dict(input=asdict(c),gate=asdict(gate),results={k:compress(v) for k,v in y.items()})
c=Column(A=.2,theta=.25,depth=.1,donor=.005,donor_area=1,gas=.006,p0=10000,rho=1000,mu=.0018,k=1e-13,pc=1000,gravity=0,cosine=0,G=1e-9)
results={}
for head in [0,250,500]:
    for load in [0,1,2]:
        key=f'{head}_{load}'
        results[key]=bundle(replace(c,inlet=head),Gate(600,200,load*head),3600)
results['time_sensitivity']={
 str(sec):{str(load):[gated(replace(c,inlet=head),sec,Gate(600,200,load*head))['volume']*c.rho for head in [0,250,500]] for load in [0,1,2]}
 for sec in [300,1800,3600,7200,14400]
}
# Compare same Q28 age 103 conditional sites at fixed gate settings (not inferred property).
native=json.loads((base/'Q-28/results.json').read_text())
for site,row in native.items():
    c=Column(**row['input']);c=replace(c,G=1e-10)
    results[site]=bundle(c,Gate(800,300),3600)
    for x in results[site]['results'].values():
        frac=x['volume']/c.donor
        for species in ('w','s'):
            x.update({f'transferred_{species}_kg':row[species]*frac,f'donor_{species}_kg':row[species]*(1-frac)})
print(json.dumps(results,indent=2,sort_keys=True))
