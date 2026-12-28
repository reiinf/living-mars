#!/usr/bin/env python3
"""Compare independent matching and modeler's export on identical rows; no selection by residual."""
import argparse,gzip,hashlib,json
from pathlib import Path
from collections import Counter
from score import bt

def test(ind,model):
    A=json.load(gzip.open(ind));B=json.load(gzip.open(model));
    def key(r,model=False):
        if model:return (r['sensor'],r['year'],r['lat0'],r['lon0E'],r['Ls'],r['LT'],r['Tb'],r['sourceBlock'],r.get('sourceView'),r.get('sourceSelection'),r.get('phase'))
        return (r['sensor'],r['my'],r['lat0'],r['lon0E'],r['LsMean'],r['LtMean'],r['TbK'],str(r['v']) if r['sensor']=='TES' else str(r['lsBin']),r.get('view'),r.get('selection'),r.get('phase'))
    index={key(r):r for r in A['rows']};assert len(index)==len(A['rows']);d=0.;de=0.;n=0;roles=Counter();seen=set()
    for r in B:
        k=key(r,True);assert k not in seen;seen.add(k);a=index[k];assert r['matched'] and a['id'] not in A['missing'];assert a['nPass']==r['nPass']
        x=A['predictions'][a['id']];assert x.keys()==r['pred'].keys()
        for name,v in x.items():
            b=r['pred'][name];d=max(d,abs(b['eps1.0']-v));de=max(de,abs(b['eps0.95']-bt(v,.95,a['sensor'])));n+=1
        roles[r['role']]+=1
    # Model excludes unsupported repeated warm-subset entries; no favorable candidate omissions.
    extra=[r for k,r in index.items() if k not in seen];assert all(r['sensor']=='MCS' and r['selection']=='warm' and r['nPass']<2 for r in extra)
    assert d<5.1e-5 and de<5.1e-5,(d,de)
    return {'pairsCompared':n,'rowsCompared':len(B),'independentRows':len(A['rows']),'extraIndependentWarmRowsBelowPassSupport':len(extra),'roles':dict(roles),'maxUnitBrightnessK':d,'maxEpsilon095BrightnessK':de,'independentSHA256':hashlib.sha256(ind.read_bytes()).hexdigest(),'modelSHA256':hashlib.sha256(model.read_bytes()).hexdigest()}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('independent',type=Path);p.add_argument('model',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(test(a.independent,a.model),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
