"""Static hypothetical topology cross-factor, equal stock and material. NOT a moving ice network."""
from model import *
import json
sites=json.loads((base/'Q-28/results.json').read_text())
out={}
hydraulic={'uniform':.0196,'corridor':.4166666666666667,'cut':0.}
contact={'uniform':math.sqrt(.14),'corridor':.1388888888888889}
for name,site in sites.items():
    by={}
    for L in (.1,.01):
        cases={}
        for hyd,g in hydraulic.items():
            for cont,f in contact.items():
                a=experiment(site,length=L,dt=15.,n=80,hours=4.,topology='none',hydraulic_scale=g,contact_fraction=f)
                cases[f'{hyd}/{cont}']={k:{i:v[i] for i in ('t','w','ice','D','p','energy_residual_J','max_interface_ledger_J')} for k,v in a['curve'].items()}
        by[str(L)]=cases
    out[name]=by
with open(Path(__file__).with_name('matched.json'),'w') as f:json.dump(out,f,indent=2,sort_keys=True)
