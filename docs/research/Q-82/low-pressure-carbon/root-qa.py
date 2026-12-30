"""Coordinator separate finite near-threshold source/receiver control."""
import run as r,model as m,json
out={}
for site,carbon in [('valles',.499),('hellas',.438)]:
 a=r.case(site,'HD',carbon=carbon,dt=10.,duration=180.)
 b=r.case(site,'Zheng',carbon=carbon,dt=10.,duration=180.)
 assert a['initial_raw']==b['initial_raw']
 assert a['flux']['water_kg']>0 and b['flux']['water_kg']<0
 for v in (a,b):assert max(v['max_error'].values())<1e-8
 out[site]=dict(carbon=carbon,HDwater=a['flux']['water_kg'],ZhengWater=b['flux']['water_kg'],HDHead=a['initial'][0]['state']['p']-a['initial'][1]['state']['p'],ZhengHead=b['initial'][0]['state']['p']-b['initial'][1]['state']['p'],HDledger=a['max_error'],ZhengLedger=b['max_error'])
print(json.dumps(out,indent=2,allow_nan=False))
