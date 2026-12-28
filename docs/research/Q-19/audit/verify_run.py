#!/usr/bin/env python3
"""Independent numerical conservation and equal-opening audit of the actual Q19 exports."""
import argparse,gzip,hashlib,json,math,statistics
from pathlib import Path
from collections import defaultdict
from identifiability import sat_ice
MW=.01801528;MD=.04334;R=8.31446261815324;LV=2.834e6
HS={'J97':R*2573.9/MW,'ZQ97':R*2697.2/MW}

def sha(x):return hashlib.sha256(x).hexdigest()
def read(p):a=gzip.decompress(p.read_bytes());return json.loads(a),sha(a)
def check(p,s,l,sources):
    pred,psha=read(p);sum0,ssha=read(s);trace,lsha=read(l);assert sum0['rawPredictionSHA']==psha and sum0['rawLedgerSHA']==lsha
    src={q.name:q for q in sources};assert all(z['file']in src and sha(src[z['file']].read_bytes())==z['sha'] for z in sum0['sourceSHA'])
    rows=pred['rows'];by={r['uid']:r for r in rows};states={};family=defaultdict(dict);maxdiff={};nseg=nskip=nt=0;ngross=0
    def compare(k,a,b,tol):
        d=abs(a-b);maxdiff[k]=max(maxdiff.get(k,0),d);assert d<tol,(k,a,b,d)
    def mass(x):return sum(x[k]for k in ('W','B','S','F'))
    for name,q in sum0['cases'].items():
        cfg=q['cfg'];pk=pred['cases'][name];fam=cfg['family'];m=cfg['mode'];family[fam][m]=q
        assert all(len(v)==len(rows)for v in pk.values())
        bySeg={z['segment']:z for z in q['segments']};states[name]=bySeg
        for i,r in enumerate(rows):
            v=pk['p'][i];mark=pk['marks'][i];seg=pk['segment'][i];z=pk['phaseUse'][i]
            if mark==0:assert v is None and seg is None and z is None;continue
            assert v>=0 and mark in [1,2,3] and seg in bySeg and bySeg[seg]['openingUid']!=r['uid'];assert z[0]>=0 and z[1]>=0
            assert bySeg[seg]['site']==r['site'] and bySeg[seg]['split']==r['split']
            if mark==3:assert r['strict'] and r['type']=='measured-skin'
            if r['type']=='air-as-skin-proxy':assert mark<3
        for z in q['segments']:
            if 'opening' not in z:nskip+=1;assert 'reason' in z;continue
            nseg+=1;a,b=z['opening'],z['end'];M=z['totalWater'];g=z['ledger']['gross'];e=z['ledger']['energy'];assert min(a[k]for k in ('W','B','S','F'))>=0 and min(b[k]for k in ('W','B','S','F'))>=0;assert a['F']==0
            compare('openingWaterKgM2',mass(a),M,1e-10);compare('closingWaterKgM2',mass(b),M,1e-10)
            compare('dryLocalKgM2',a['D'],b['D'],1e-11);compare('dryRemoteKgM2',a['Db'],b['Db'],1e-11)
            compare('adsGrossKgM2',b['S']-a['S'],g['ads']-g['des'],3e-11);compare('frostGrossKgM2',b['F']-a['F'],g['condF']-g['sublF'],3e-11);compare('partnerGrossKgM2',a['B']-b['B'],g['BtoA']-g['AtoB'],3e-11);ngross+=1
            compare('sorbEnergyJm2',e['latentS'],HS[cfg['mat']]*(b['S']-a['S']),1e-4);compare('frostEnergyJm2',e['latentF'],LV*(b['F']-a['F']),1e-4)
            compare('enthalpyJm2',b['H']-a['H'],e['dH'],1e-4);compare('heatIdentityJm2',e['dH'],e['sensibleFixed']+e['sensPhase']-e['latentF']-e['latentS'],2e-6);compare('externalHeatJm2',e['signedExternalHeat'],e['dH']-e['workVdPwater'],2e-6)
            if not cfg['frost']:assert b['F']==a['F']==0 and g['condF']==0 and g['sublF']==0
            if not cfg['sorb']:assert b['S']==a['S'] and g['ads']==g['des']==0
            assert z['ledger']['maxMass']<1e-8 and z['ledger']['maxStepEnergy']<1e-7
        # All recorded traces (10 central modes when exported), each bin separately.
        prev={}
        for t in trace.get(name,[]):
            k=t['segment'];z=bySeg[k];a=prev.get(k,z['opening']);g=t['delta']['gross'];e=t['delta']['energy'];nt+=1
            compare('traceMassKgM2',mass(t),z['totalWater'],4e-12);compare('traceStateTotalKgM2',mass(t),t['total'],4e-12)
            compare('traceAdsGrossKgM2',t['S']-a['S'],g['ads']-g['des'],5e-12);compare('traceFrostGrossKgM2',t['F']-a['F'],g['condF']-g['sublF'],5e-12);compare('traceRemoteGrossKgM2',a['B']-t['B'],g['BtoA']-g['AtoB'],5e-12)
            p0=t['P']*t['W']/(t['W']+MW/MD*t['D']);compare('tracePressurePa',t['p'],p0,2e-5)
            if cfg['frost'] and 110<t['skin']<=273.16:assert t['p']<=sat_ice(t['skin'])+2e-6
            compare('traceEnergyJm2',e['dH'],e['sensibleFixed']+e['sensPhase']-e['latentF']-e['latentS'],2e-6)
            prev[k]=t
    nPair=0
    for f,group in family.items():
        kk=list(group);ref=group[kk[0]];a={z['segment']:z for z in ref['segments']}
        for m,g in group.items():
            b={z['segment']:z for z in g['segments']};assert a.keys()==b.keys()
            for i,z in a.items():
                y=b[i];assert ('opening' in z)==('opening' in y)
                if 'opening' in z:
                    assert z['opening']==y['opening'],(f,i,m);assert z['totalWater']==y['totalWater'];nPair+=1
    return {'predictionsRawSHA':psha,'summaryRawSHA':ssha,'ledgerRawSHA':lsha,'nCases':len(sum0['cases']),'nFamilies':len(family),'nPhysicalSegments':nseg,'nIncompatibleGeometrySegments':nskip,'nSameOpeningComparisons':nPair,'nGrossLedgerSegments':ngross,'nDetailedTraceBins':nt,'maxDifferences':maxdiff,'status':'Numerical/ledger verification only; prescribed weather/initial soil reservoir and volume are not observed or calibrated.'}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('predictions',type=Path);p.add_argument('summary',type=Path);p.add_argument('ledger',type=Path);p.add_argument('out',type=Path);p.add_argument('sources',nargs='+',type=Path);a=p.parse_args();a.out.write_text(json.dumps(check(a.predictions,a.summary,a.ledger,a.sources),indent=2,sort_keys=True,allow_nan=False)+'\n')
