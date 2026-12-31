"""Instantaneous source contact resistance from actual archived thermal states.
Not a new trajectory or fitted high-temperature conductivity."""
from experiment import old,opening,P,SOL
import numpy as np,json
rows=[]
for label in ('mineral','rad','refined'):
    x,Q,S,TD,y,T,src,meta=opening(label)
    a=np.load(P/f'{label}.npz')
    mode=json.loads((P/f'results-{label}.json').read_text())['mode']
    for j in [-1,0,len(a['history'])//2,len(a['history'])-1]:
        if j==-1: td,ts,t=TD,T,0.
        else: td,ts,t=a['steps_TD'][j],a['steps_T'][j],float(a['history'][j,0])
        soil_factor=old.factor(np.array([td[0,-1]]),mode)[0]
        soilR=.5*src['bottomDz']/(src['lambdaSoil']*soil_factor)
        variants=[]
        for k in (.041,.037):
            sourceR=.5*src['depth']/src['n']/k
            contact=src['fraction']/(soilR+sourceR)
            interior=src['fraction']*k/(src['depth']/src['n'])
            variants.append(dict(kWmK=k,sourceHalfResistanceM2KW=sourceR,soilHalfResistanceM2KW=soilR,contactConductanceWm2K=contact,internalConductanceWm2K=interior,contactRateWm2=float(contact*(ts[0]-td[0,-1])),internalRatesWm2=(interior*np.diff(ts)).tolist(),relativeChangeFromInherited=contact/(variants[0]['contactConductanceWm2K'] if variants else contact)-1.))
        rows.append(dict(case=label,elapsedSols=t/SOL,receiverK=float(td[0,-1]),sourceK=ts.tolist(),variants=variants))
(P/'path-sensitivity.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
print(json.dumps(rows[:1]+rows[3:4],indent=2))
