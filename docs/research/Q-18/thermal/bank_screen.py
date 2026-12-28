#!/usr/bin/env python3
"""Ancillary apparent-I harmonic proxy screen of actual Q18 bank. Not observational selection."""
from pathlib import Path
import math,cmath,json,os,subprocess,hashlib
import thermal18 as t
h=t.HERE
find=lambda env,paths,fn:next(p for p in ([Path(os.environ[env])] if env in os.environ else [])+paths if (p/fn).exists())
q17=find('Q18_Q17_FOLDER',[h.parent.parent/'Q-17',h.parent/'mars-live-q17/docs/research/Q-17'],'map/sectors.json')
mo=find('Q18_MODEL',[h.parent/'model',h.parent/'mars-q18-model'],'bank.mjs')
ma=find('Q18_MAP',[h.parent/'map',h.parent/'mars-q18-map'],'substrate.json')
mapraw=(q17/'map/sectors.json').read_bytes();pqraw=(ma/'substrate.json').read_bytes()
maps=sorted(json.loads(mapraw)['sectors'],key=lambda x:(x['bandIndex'],x['lonEastDeg']))
pq={x['id']:x for x in json.loads(pqraw)['sectors']}
js="import {cases} from "+json.dumps((mo/'bank.mjs').resolve().as_uri())+";console.log(JSON.stringify(cases));"
bank=json.loads(subprocess.check_output(['node','--input-type=module','-e',js]));rawbank=json.dumps(bank,sort_keys=True,separators=(',',':')).encode()
for x in maps:x['IUsed']=x['thermalInertiaCoverage']*x['thermalInertia']+(1-x['thermalInertiaCoverage'])*100.
M={b:sum(x['IUsed']for x in maps if x['bandIndex']==b)/12 for b in (6,7)}
def values(p,B,arch):return t.skin(p,'sol',B,architecture=arch)
def hom(h,B):
    den=t.FLUX['sol']/abs(h);i=(-B+math.sqrt(2*den*den-B*B))/2/math.sqrt(t.FREQ['sol']/2)
    ref=t.FLUX['sol']/(B+i*cmath.sqrt(1j*t.FREQ['sol']))
    return i,math.degrees(cmath.phase(h/ref))
def score_one(cfg,T):
    B=t.B(T);rows=[]
    for x in maps:
       I=(100. if cfg['map']=='none' else M[x['bandIndex']]if cfg['map'] in ('mean','meanP')else x['IUsed'])*cfg['scaleI']
       d=cfg['depth'];cv=cfg['Cv'];i2=cfg.get('I2',800.)
       if cfg['kind']=='pq19':
          bins=pq[x['id']]['pq19']['bins'];w=sum(a['areaFraction']for a in bins);z=0j
          for a in bins:z+=a['areaFraction']*values([a['upperInertia'],cv,a['depthM'],i2],B,'two')
          z+=(1-w)*values([I,1e6,.12,800.],B,'q17')
       else:
          z=values([I,cv,d,i2],B,'q17' if cfg['kind']=='old' else 'two')
       Ieff,phase=hom(z,B);native=x['thermalInertia'];weighted=x['IUsed']
       rows.append(dict(id=x['id'],Ieff=Ieff,IobsNativeMean=native,IusedPriorMixed=weighted,ratioNative=Ieff/native,ratioUsed=Ieff/weighted,phaseDeltaDeg=phase))
    def agg(key):
       r=[a[key]for a in rows]
       return dict(nWithin20=sum(.8<=v<=1.2 for v in r),ratioMin=min(r),ratioMax=max(r),ratioMean=sum(r)/len(r))
    return dict(rawObservationProxy=agg('ratioNative'),priorMixedProxy=agg('ratioUsed'),phaseAbsMaxDeg=max(abs(x['phaseDeltaDeg'])for x in rows),sectorRows=rows if T==180 else None)
o=dict(method='Conditional linear dry sol harmonic, nominal 145/180/220K, ignores actual local time, season, atmosphere/retrieval, frost and heterogeneity except PQ covered facet complex linear averaging. Native maps not scalar whole harmonic observations. ±20% sensitivity, NOT admissibility gate or independent source.',bankSHA=hashlib.sha256(rawbank).hexdigest(),mapSHA=hashlib.sha256(mapraw).hexdigest(),pqSHA=hashlib.sha256(pqraw).hexdigest(),rows=[])
for c in bank:
    o['rows'].append(dict(name=c['name'],architecture=c['kind'],dryTemperatureK={str(T):score_one(c,T)for T in(145,180,220)}))
(h/'bank_screen.json').write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
