#!/usr/bin/env python3
"""Compact replay inventory, numerical comparisons and example traces; no selection on outcomes."""
import argparse,json,gzip,math,hashlib,statistics as st
from pathlib import Path
HERE=Path(__file__).parent
sha=lambda b:hashlib.sha256(b).hexdigest()
raw=lambda p:gzip.decompress(p.read_bytes())
def read(p):return json.loads(raw(p))
def make(work,out):
 s=read(work/'case-summaries.json.gz');x=read(work/'predictions.json.gz');l=read(work/'core-ledger.json.gz')
 p=x['cases'];r=x['rows'];cc=s['cases'];assert sha(raw(work/'predictions.json.gz'))==s['rawPredictionSHA'];assert sha(raw(work/'core-ledger.json.gz'))==s['rawLedgerSHA']
 sc=json.loads((work/'score-summary.json').read_text());assert sc['rawScoresSHA']==sha(raw(work/'scores.json.gz'))
 maxcase=lambda f:max(((n,f(c)) for n,c in cc.items()),key=lambda z:z[1])
 stats={'nCases':len(cc),'nSegmentsGeometry':s['nMeteorologySegments'],'nInputRows':s['nInputRows'],'nHumidityRows':s['nHumidityRows'],'nModeledCaseSegments':sum(sum('opening'in q for q in c['segments'])for c in cc.values()),'nIncompatibleGeometry':sum(sum('opening'not in q for q in c['segments'])for c in cc.values()),'maxMassResidualKgM2':maxcase(lambda c:c['totals']['maxMass']),'maxEnthalpyResidualJm2':maxcase(lambda c:c['totals']['maxStepEnergy']),'casesExceedingDryColumnAtLeastOnce':sum(c['totals']['domain']['columnExceed']>0 for c in cc.values()),'casesPressureGuardAtLeastOnce':sum(c['totals']['domain']['pressureGuard']>0 for c in cc.values()),'casesIceAboveTripleAtLeastOnce':sum(c['totals']['domain']['iceAboveTriple']>0 for c in cc.values()),'sourceSHA':s['sourceSHA']}
 stats['rawSHAs']={n:sha(raw(work/n))for n in ('case-summaries.json.gz','predictions.json.gz','core-ledger.json.gz','scores.json.gz')}
 stats['compressedSHAs']={n:sha((work/n).read_bytes())for n in stats['rawSHAs']}
 stats['refinement']={}
 for mat in ('J97','ZQ97'):
  for mode in ('combined','frost','transport'):
   k=f'{mat}_{mode}';a=p[f'{mat}_H100_d10_{mode}']['p'];b=p[f'{mat}_refine60s_{mode}']['p']
   z={}
   for group,cond in [('all',lambda r:True),('JezeroWetMeasured',lambda r:r['site']=='Jezero' and 290<=r['sol']<=300 and r['type']=='measured-skin'),('PhoenixHeld',lambda r:r['site']=='Phoenix'and r['split']=='holdout')]:
    d=[u-v for u,v,rr in zip(a,b,r)if u is not None and v is not None and cond(rr)]
    z[group]={'N':len(d),'maxAbsPa':max(map(abs,d))if d else None,'rmsPa':math.sqrt(sum(t*t for t in d)/len(d))if d else None}
   stats['refinement'][k]=z
 stats['openings']={}
 for mat in ('J97','ZQ97'):
  q=cc[f'{mat}_H100_d10_combined']['segments'];stats['openings'][mat]={}
  for site,kind in [('Phoenix','air-as-skin-proxy'),('Jezero','measured-skin')]:
   v=[j for j in q if j['site']==site and j['type']==kind and 'opening'in j]
   stats['openings'][mat][site]={'N':len(v),'medianAdsKgM2':st.median(j['opening']['S']for j in v),'medianGasAPlusBKgM2':st.median(j['opening']['W']+j['opening']['B']for j in v),'medianAdsToGasRatio':st.median(j['openingSoilGasRatio']for j in v),'nSegmentsWithFrostCondensation':sum(j['ledger']['gross']['condF']>0 for j in v),'medianGrossFrostCondKgM2PerIndependentSegment':st.median(j['ledger']['gross']['condF']for j in v),'maxGrossFrostCondKgM2PerIndependentSegment':max(j['ledger']['gross']['condF']for j in v)} if v else None
 # Earliest chronologically qualifying >=4 post-opening observed points in each context; no values inspected.
 q=cc['J97_H100_d10_combined']['segments'];examples=[]
 for site,kind,split in [('Phoenix','air-as-skin-proxy','holdout'),('Jezero','measured-skin','holdout')]:
  a=next(j for j in q if j['site']==site and j['type']==kind and j['split']==split and j.get('nObs',0)>=4)
  g=a['segment'];ex={'selection':'Earliest chronological segment with >=4 subsequent humidity bins per named context; descriptive only.','segment':a,'core':{n:[z for z in v if z['segment']==g]for n,v in l.items()}};examples.append(ex)
 payload=(json.dumps(examples,separators=(',',':'),allow_nan=False)+'\n').encode();out.mkdir(parents=True,exist_ok=True)
 (out/'example-ledger.json.gz').write_bytes(gzip.compress(payload,mtime=0));stats['exampleLedgerRawSHA']=sha(payload)
 (out/'checks.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')
 print(json.dumps({k:stats[k]for k in ('nCases','nSegmentsGeometry','nModeledCaseSegments','nIncompatibleGeometry','maxMassResidualKgM2','maxEnthalpyResidualJm2','casesExceedingDryColumnAtLeastOnce','casesPressureGuardAtLeastOnce')},indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=HERE/'work');p.add_argument('--out',type=Path,default=HERE);a=p.parse_args();make(a.work,a.out)
