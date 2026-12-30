import json
from model import *
sites=json.loads((base/'Q-28/results.json').read_text())
cases={'instant':{'instant':True},'one_face':{},'distributed':{'length':.01},'no_contact':{'contact':False},
       'no_freeze':{'freeze':False},'vent':{'G':1e-10},'vent_distributed':{'length':.01,'G':1e-10},
       'disconnected':{'connected':False},'dry':{'donor':False},'phoenix':{'k':.085,'Cv':1.05e6},
       'lower_Cv':{'Cv':.039/3.93e-8},'cold_H_half':{'cold_multiplier':.5},'cold_H_twice':{'cold_multiplier':2},
       'warm':{'Trock':None}}
out={}
for name,site in sites.items():
    out[name]={}
    for typ,kw in cases.items():
        print(name,typ,flush=True,file=__import__('sys').stderr)
        if typ=='warm':kw={'Trock':2.415 if name=='valles' else .353}
        out[name][typ]=experiment(site,**kw,dt=15.,hours=24.)
with open(__file__.replace('run.py','results.json'),'w') as f:json.dump(out,f,indent=2,sort_keys=True)
