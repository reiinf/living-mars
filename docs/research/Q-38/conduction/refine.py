"""Second-round stress checks: temporal refinement beyond 1h, finite interface resistance, and independent high-conductivity limit."""
import json
from model import *
sites=json.loads((base/'Q-28/results.json').read_text())
out={}
for name,site in sites.items():
    by={}
    for L in (.1,.01):
        fine={}
        for dt,n in ((15.,40),(7.5,80),(3.75,80)):
            a=experiment(site,length=L,dt=dt,n=n,hours=4)
            fine[f'{n}/{dt}']={k:{i:v[i] for i in ('t','w','ice','D','p','energy_residual_J')} for k,v in a['curve'].items()}
        by[str(L)]=fine
    by['resistance']={}
    for L in (.1,.01):
        by['resistance'][str(L)]={}
        for resistance in (.1,1.,10.,100.):
            a=experiment(site,length=L,hface=.039/L/resistance,n=80,dt=7.5)
            by['resistance'][str(L)][str(resistance)]={i:a[i] for i in ('t','w','ice','D','p','energy_residual_J','max_interface_ledger_J')}
    by['fast_limit']={}
    for dt in (5.,1.,.25):
        a=experiment(site,length=.01,k=1000.,n=20,dt=dt,hours=.05,sample_hours=())
        b=q.experiment(site,dt=dt,hours=.05)
        by['fast_limit'][str(dt)]={i:abs(a[i]-b[i]) for i in ('t','w','ice','D','p')}
    out[name]=by
with open(Path(__file__).with_name('refinement.json'),'w') as f:json.dump(out,f,indent=2,sort_keys=True)
