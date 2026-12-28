#!/usr/bin/env python3
"""Independent numerical envelope check of all fixed Q18 temperature cases. No ice-selection output."""
import argparse,gzip,hashlib,json,math,statistics
from pathlib import Path
import numpy as np

PAIR=[('L1_B200','Refine_L1_B200'),('L12_B800','Refine_L12_B800'),('L48_B1400','Refine_L48_B1400'),('L6_B800_C0.55','OpenT_L6_B800_C0.55'),('L24_B800_C1.55','OpenT_L24_B800_C1.55'),('L12_B800','OpenT_L12_B800_C1'),('MeanL12_B800','MeanL12_B800_sameP'),('MeanL12_B800_sameP','L12_B800')]

def check(p):
    z=json.loads(p.read_bytes());c=z['checks'];shape=z['meta']['shape'];cfgs=z['meta']['bank'];assert len(c)==len(cfgs) and set(c)=={x['name'] for x in cfgs}
    data={}
    for key,v in c.items():
        cfg=v['cfg'];assert cfg in cfgs
        raw=gzip.decompress((p.parent/(key+'.temp.u16le.gz')).read_bytes());assert hashlib.sha256(raw).hexdigest()==v['temperatureRawSHA']
        a=np.frombuffer(raw,dtype='<u2').reshape(shape);assert np.count_nonzero(a)==v['thermalSamples']
        if cfg['n']==1:assert not np.count_nonzero(a)
        else:assert np.all((a==0)|((a>=8000)&(a<=35000)))
        data[key]=a
        assert v['conservation']['maxMassResidualKgGlobalM2']<1e-8
        assert v['conservation']['maxLocalStepResidualJm2']<1e-4
        if cfg['opening']=='energy': assert v['opening']['maxAbsoluteJm2']<1e-4
        if v['exactQ17RerunMaxMassErrorKgM2'] is not None:assert v['exactQ17RerunMaxMassErrorKgM2']<1e-7
    sensitivity={};ls=np.asarray(z['meta']['Ls']);warm=(ls>=240)&(ls<360)
    for a,b in PAIR:
        if a not in data or b not in data:continue
        x,y=data[a],data[b];common=(x>0)&(y>0);assert np.all((x>0)==(y>0))
        d=(x.astype(float)-y.astype(float))/100
        out={}
        for k,r in [('all',common),('warmSeason',common&warm[:,None,None])]:
            v=d[r];out[k]={'n':len(v),'rmsK':float(np.sqrt(np.mean(v**2))),'maxAbsK':float(np.max(np.abs(v))),'biasK':float(np.mean(v))}
        sensitivity[a+' vs '+b]=out
    maxcase=lambda f,cs: {'name':max(cs,key=lambda k:f(c[k])),'value':max(f(c[k]) for k in cs)}
    energy=[k for k in c if c[k]['cfg']['opening']=='energy'];replays=[k for k in c if c[k]['exactQ17RerunMaxMassErrorKgM2'] is not None]
    return {'indexSHA256':hashlib.sha256(p.read_bytes()).hexdigest(),'nCases':len(c),'nResolved':sum(bool(np.count_nonzero(a)) for a in data.values()),'conservation':{'maxMassKgGlobalM2':maxcase(lambda v:v['conservation']['maxMassResidualKgGlobalM2'],c),'maxStepJm2':maxcase(lambda v:v['conservation']['maxLocalStepResidualJm2'],c),'maxGlobalResidualJm2':maxcase(lambda v:abs(v['conservation']['globalEnergyResidualJm2']),c),'maxOpeningEnergyPreservedJm2':maxcase(lambda v:v['opening']['maxAbsoluteJm2'],energy),'maxOpeningTemperatureShiftK':maxcase(lambda v:v['opening']['maxTemperatureShiftK'],c),'maxPriorControlMassRoundingKgM2':maxcase(lambda v:v['exactQ17RerunMaxMassErrorKgM2'],replays)},'openingTemperatureSensitivity':{k:c[k]['opening'] for k in c if c[k]['cfg']['opening']=='temperature'},'pairSensitivity':sensitivity,'warnings':['Energy-preserving Cv remap can shift imposed opening temperature significantly; temperature-preserving stress cases have explicitly different opening enthalpy and must not be interpreted as matched-energy outcomes.','Frozen atmosphere; conservation residual does not make boundary flux or seasonal feedback validated.','No new HEND or other frost scores examined.']}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('index',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(check(a.index),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
