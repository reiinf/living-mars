import json
from model import *
input=json.loads((base/'Q-28/results.json').read_text())
cases={'coupled':{},'insoluble':{'rate':0},'no_ice':{'freeze':False},
 'warm':{'Trock':2.415},'parallel':{'topology':'parallel'},'neck':{'topology':'neck'},
 'vent':{'G':1e-10},'vent_insoluble':{'G':1e-10,'rate':0},'disconnected':{'connected':False},
 'dry':{'donor':False},'cold_H_half':{'cold_multiplier':.5},'cold_H_twice':{'cold_multiplier':2},
 'no_solution_heat':{'heat':0},'strong_solution_heat':{'heat':-30000}}
out={}
for name,site in input.items():
 out[name]={k:experiment(site,**({**v,'Trock':2.415 if name=='valles' else .353} if k=='warm' else v)) for k,v in cases.items()}
print(json.dumps(out,indent=2,sort_keys=True))
