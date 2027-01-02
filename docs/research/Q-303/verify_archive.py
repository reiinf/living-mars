"""Read-only, source-pinned audit of archived raw states and the event report.
To recompute physical model from source checkpoint use reproduce.sh in a clean
Q-303 directory. Replays recorded here are verified independently by audit.py
and events.py during that reproduction, not merely by this static checker."""
import json, hashlib, numpy as np
from pathlib import Path
P=Path(__file__).parent.resolve();root=P.parents[2]
def J(name):return json.loads((P/name).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run():
    manifest=J('manifest.json');src=J('sources.json');n=0
    assert set(manifest)=={p.name for p in P.iterdir() if p.is_file() and p.name!='manifest.json' and p.suffix not in ('.tmp','.pyc')};n+=1
    for name,h in manifest.items():assert sha(P/name)==h and (P/name).stat().st_size<800000;n+=2
    for name,h in src.items():assert sha(root/name)==h;n+=1
    prior=J('../Q-296/continue-index.json');doc=J('continue-index.json')
    last=prior['chunks'][-1];pr=P.parent/'Q-296'/last['file']
    assert sha(pr)==last['sha']=='c01d62380c1eb87bbc1cdc21de07c51dacdd115b351e9303f8976afab07060b6';n+=2
    with np.load(pr,allow_pickle=False) as a:before=a['states'][-1].copy()
    assert doc['sourceElapsed']==prior['elapsed'] and doc['sourceSteps']==prior['steps'];n+=2
    assert doc['sourceCalendar']==[last['calendarIndex'],last['remainingMacro']];n+=1
    assert doc['status']=='complete' and doc['targetSols']==12 and len(doc['chunks'])==12;n+=3
    r=J('retreat.json');routeIndex=J('route-index.json')
    # Zonal weights from 10-degree spherical zones, independent area formula.
    lat=np.array(r['latitude']);wb=(np.sin(np.deg2rad(lat+5))-np.sin(np.deg2rad(lat-5)))/2
    assert len(lat)==18 and abs(wb.sum()-1)<1e-14;n+=2
    # Gravity 3.71 m/s² is a pinned explicit Q70/model.py parameter.
    g=3.71
    assert abs(g*(wb@before[:,[0,1,2,4,5,6]].sum(axis=1))-doc['initial']['P'])<1e-9;n+=1
    assert np.array_equal(before[:,9],r['openingGround']);n+=1
    steps=doc['sourceSteps'];lastTime=doc['sourceElapsed'];data={};pathSum=np.zeros(3);signMacro=np.zeros(3,int);signSol=np.zeros(3,int)
    tcounts=np.zeros((18,3),int);allDiff=[]
    for c,route,daily in zip(doc['chunks'],routeIndex,r['daily']):
        pref=c.get('entryPrefix','')
        assert c['route']==route and sha(P/c['file'])==c['sha'] and sha(P/route['file'])==route['sha'];n+=3
        with np.load(P/c['file'],allow_pickle=False) as a:s=a[pref+'states'];rec=a[pref+'records'];stats=a[pref+'stats']
        with np.load(P/route['file'],allow_pickle=False) as a:rt=a[route['key']]
        assert np.array_equal(before,s[0]);n+=1
        assert np.array_equal(rec[:,4],np.arange(steps,steps+len(rec)));n+=len(rec)
        assert np.all(np.isfinite(s)) and np.all(s[:,:,[0,1,2,4,5,6,9]]>=0) and np.all(np.isfinite(rt));n+=3
        assert abs(lastTime-rec[0,0])<1e-9 and abs(c['end']-rec[-1,0]-rec[-1,1])<1e-7;n+=2
        dg=np.diff(s[:,:,9],axis=0);assert np.max(abs(dg-rt[:,:,:,1:].sum((1,3))))<1e-9;n+=dg.size
        snow=rt[:,:,:,1].sum(1);dep=np.maximum(rt[:,:,:,2],0).sum(1);sub=np.minimum(rt[:,:,:,2],0).sum(1)
        p=g*(s[:,:,[0,1,2,4,5,6]].sum(2)@wb);diff=np.diff(p)
        paths=-g*(np.stack((snow,dep,sub),axis=1)@wb);res=diff-paths.sum(1)
        assert np.max(abs(res))<1e-9;n+=len(res)
        assert np.max(abs(paths.sum(0)-daily['pathsPa']))<1e-8;n+=3
        assert np.max(abs(np.array([p[0],p[-1]])-np.array([daily['Pstart'],daily['Pend']])))<1e-9;n+=2
        # Independently exact count of strictly positive and zero accepted
        # stocks. For pressure near-zero tolerance, use route sign check
        # against archived arithmetic (no sign assumptions).
        tcounts[:,0]+=np.sum((s[:-1,:,9]>0)&(s[1:,:,9]==0),axis=0)
        tcounts[:,1]+=np.sum((s[:-1,:,9]==0)&(s[1:,:,9]>0),axis=0)
        tcounts[:,2]+=np.sum((s[:-1,:,9]>0)&(s[1:,:,9]<s[:-1,:,9]),axis=0)
        allDiff.extend(diff.tolist());signMacro += [int(np.sum(diff<0)),int(np.sum(diff==0)),int(np.sum(diff>0))]
        signSol += [int(p[-1]<p[0]),int(p[-1]==p[0]),int(p[-1]>p[0])]
        assert abs(float(rec[:,1].sum())-doc['solSec'])<1e-7;n+=1
        pathSum+=paths.sum(0);steps+=len(rec);lastTime=c['end'];before=s[-1].copy()
        data[c['sol']]=(s,rec,rt)
    assert steps==doc['steps'] and lastTime==doc['elapsed'];n+=2
    assert np.array_equal(signMacro,r['macroPressureSignCounts']) and np.array_equal(signSol,r['solPressureSignCounts']);n+=6
    assert abs(min(allDiff)-r['macroPressureDeltaMinPa'])<1e-9 and abs(max(allDiff)-r['macroPressureDeltaMaxPa'])<1e-9;n+=2
    assert abs((doc['elapsed']-doc['sourceElapsed'])-doc['targetSols']*doc['solSec'])<1e-7;n+=1
    assert np.array_equal(before[:,9],r['finalGround']);n+=1
    assert np.array_equal(tcounts,np.array(r['transitions'])[:,:3]);n+=18*3
    assert np.max(abs(pathSum-r['pathPressureTotalPa']))<1e-8;n+=3
    with np.load(P/'retreat-replay.npz',allow_pickle=False) as arc:
        for ev in r['events']:
            s,rec,rt=data[ev['sol']];i=ev['localStep'];b=ev['band'];key=ev['rawKey']
            assert np.array_equal(arc[key+'_state'],s[i:i+2]) and np.array_equal(arc[key+'_record'],rec[i]);n+=2
            st=arc[key+'_stages'];labels=doc['stageKeys'];actual=[s[i,b,9],st[labels.index('P1'),b,9],st[labels.index('P2'),b,9]]
            assert np.array_equal(actual,ev['actualHalfStockKgM2']);n+=3
            if ev['type']=='positiveToZeroMacro':assert s[i,b,9]>0 and s[i+1,b,9]==0 and actual[-1]==0;n+=3
            elif ev['type']=='zeroToPositiveMacro':assert s[i,b,9]==0 and s[i+1,b,9]>0;n+=2
            elif ev['type']=='netLossMacro':assert 0<s[i,b,9] and s[i+1,b,9]<s[i,b,9];n+=2
    with np.load(P/'retreat-replay.npz',allow_pickle=False) as arc:
        for label in ('confirmedPhaseExhaustions','confirmedPhaseStarts'):
            for ev in r[label]:
                s,rec,rt=data[ev['sol']];i=ev['localStep'];b=int(np.flatnonzero(lat==ev['latitude'])[0]);h=ev['half'];st=arc[ev['rawKey']+'_stages'];labels=doc['stageKeys'];before=s[i,b,9] if h==0 else st[labels.index('P1'),b,9];after=st[labels.index('P1' if h==0 else 'P2'),b,9]
                assert before==ev['preKgM2'] and after==ev['postKgM2'];n+=2
                assert ev['directDmKgM2']==rt[i,h,b,2] and ev['snowKgM2']==rt[i,h,b,1];n+=2
                assert (before>0 and after==0) if label.endswith('Exhaustions') else (before==0 and after>0);n+=2
    for reg in r['realizedS55ExhaustionRegimes']:
        rr=[r['daily'][sol-1] for sol in reg['sols']]
        assert len(rr)==reg['n'] and abs(np.mean([x['Pend']-x['Pstart']for x in rr])-reg['pressurePaPerSol'])<1e-8;n+=2
    trend=J('trend.json');assert trend['priorRetreatSha']==sha(P.parent/'Q-296/retreat.json') and trend['acceptedSteps']==r['steps'];n+=2
    b55=int(np.flatnonzero(lat==-55)[0]);b75=int(np.flatnonzero(lat==75)[0])
    assert trend['S55NewPositiveEndpoints']==sum(int((s[1:,b55,9]>0).sum())for s,_,_ in data.values());n+=1
    assert trend['N75NewPositiveEndpoints']==sum(int((s[1:,b75,9]>0).sum())for s,_,_ in data.values());n+=1
    with np.load(P/'trend-replay.npz',allow_pickle=False) as a:
        for label,e in trend['pressureExtrema'].items():
            s,rec,rt=data[e['sol']];i=e['localStep']
            assert np.array_equal(a[label+'_state'],s[i:i+2]) and np.array_equal(a[label+'_record'],rec[i]);n+=2
            assert e['exactUncachedEndpointStats'];n+=1
            pp=g*(s[i:i+2,:,[0,1,2,4,5,6]].sum(2)@wb)
            assert abs(pp[1]-pp[0]-e['deltaPa'])<1e-9;n+=1
    assert abs(trend['newRatePaPerSol']-pathSum.sum()/len(doc['chunks']))<1e-8;n+=1
    e=J('exchange-signs.json');assert e['priorIndexSha']==sha(P.parent/'Q-296/continue-index.json');n+=1
    counts=np.zeros((18,3),int)
    for _,_,rt in data.values():
        counts+=np.stack((rt[:,:,:,1]>0,rt[:,:,:,2]<0,rt[:,:,:,2]>0),axis=-1).sum((0,1))
    assert np.array_equal(counts,e['currentCounts']);n+=18*3
    assert len(e['newEvents'])==int(np.sum((np.array(e['priorCounts'])==0)&(counts>0)));n+=1
    inactive=e.get('inactiveFormerSigns',[])
    assert len(inactive)==int(np.sum((np.array(e['priorCounts'])>0)&(counts==0)));n+=1
    for ev in inactive:
        b=ev['band'];k=e['pathOrder'].index(ev['kind'])
        assert ev['priorCount']==e['priorCounts'][b][k] and ev['currentCount']==0 and counts[b,k]==0;n+=3
    if e['newEvents']:
        with np.load(P/'exchange-replay.npz',allow_pickle=False) as a:
            for ev in e['newEvents']:
                st,rec,rt=data[ev['sol']];i=ev['localStep'];b=ev['band'];h=ev['half'];k=e['pathOrder'].index(ev['kind'])
                assert rt[i,h,b,1 if k==0 else 2]==ev['amount'];n+=1
                assert np.array_equal(a[ev['rawKey']+'_state'],st[i:i+2]) and np.array_equal(a[ev['rawKey']+'_record'],rec[i]);n+=2
    dip=J('pressure-dip.json');sens=J('dip-sensitivity.json')
    assert dip['sourceIndexSha']==sens['sourceIndexSha']==sha(P/'continue-index.json');n+=2
    dr=dip['rows'];assert dr[0]['deltaPPa']>0 and dr[1]['deltaPPa']<0 and dr[2]['deltaPPa']>0;n+=3
    for row in dr:
        st,rec,rt=data[row['sol']];i=row['localStep']
        assert row['forcingIndex']==int(rec[i,2]) and row['elapsedStart']==rec[i,0] and row['h']==rec[i,1];n+=3
        direct=np.array([v['dmKgM2']for v in row['surface']]).reshape(2,18)
        assert np.array_equal(direct,rt[i,:,:,2]);n+=36
        assert np.max(abs(np.array(row['pressureByBandPa'])+g*direct.sum(0)*wb))<1e-9;n+=18
    sol=sens['openingSol'];i=sens['openingLocalStep'];st,rec,rt=data[sol]
    with np.load(P/'pressure-neighbors.npz',allow_pickle=False) as a:
        assert np.array_equal(a[f'step{i:02}_states'],st[i:i+2]);n+=1
        z=a[f'step{i:02}_stages'];labels=doc['stageKeys'];b=17;u=z[labels.index('P2'),b];v=z[labels.index('C3'),b]
        assert np.array_equal(u[8:],v[8:]) and np.max(abs((v[:8]-u[:8]).reshape(2,4)-dip['precedingContactTrigger']['lowerUpperCO2InertIceEnthalpyChanges']))<1e-10;n+=2
    with np.load(P/'dip-sensitivity.npz',allow_pickle=False) as a:
        for case in sens['cases']:
            h=case['h'];arr=a[f'h{int(h)}_states'];assert np.array_equal(arr[0],st[i]);n+=1
            if h==1200:assert np.array_equal(arr,st[i:i+3]);n+=1
            assert case['status']=='complete' and case['coveredSeconds']==2400 and len(arr)==int(2400/h)+1;n+=3
            pp=g*(arr[:,:,[0,1,2,4,5,6]].sum(2)@wb);diff=np.diff(pp);assert int(np.sum(diff<0))==case['negativeSteps'];n+=1
            assert abs(float(pp[-1]-pp[0])-case['totalDeltaPa'])<1e-9 and abs(float(arr[-1,-1,9])-case['finalN85KgM2'])<1e-9;n+=2
            C=arr[:,:,[0,2,4,6,9]].sum(2)@wb;NC=arr[:,:,[1,5]].sum(2)@wb;E=arr[:,:,[3,7,8]].sum(2)@wb
            ledger=np.array([r['netExternalEnergyJm2'] for r in case['rows']])
            assert np.max(abs(C-C[0]))<1e-8 and np.max(abs(NC-NC[0]))<1e-8 and np.max(abs(np.diff(E)-ledger))<2e-6;n+=3*len(diff)
    ver=J('continue-verification.json')
    assert ver['acceptedSteps']==r['steps']==steps-doc['sourceSteps'];n+=2
    assert ver['lastStateSha']==doc['chunks'][-1]['sha'];n+=1
    assert all(x['exactEndpoint'] and x['exactStats']for x in r['exactUncachedReplays']);n+=2*len(r['exactUncachedReplays'])
    branch=J('branch-verification.json');assert branch['currentCounts']=={k:sum(len(c[k])for c in doc['chunks'])for k in ('repaired','phasefix','extensions')};n+=3
    paths=J('pathway-verification.json')
    pv=paths['global_'];assert abs(pv['netGroundPressureContributionPa']-pathSum.sum())<1e-8;n+=1
    prov=J('provenance.json');ret=J('retention.json')
    for scope in ('Q303','Q296_to_Q303','Q215_to_Q303'):
        for reg in ('north','south','global_'):
            a=prov[scope][reg];b=ret[scope][reg];lo=np.array(a['lowerKg']);hi=np.array(a['upperKg']);tol=max(1e-5,a['groundKg']*1e-12)
            assert np.all(lo<=hi+1e-4) and lo.sum()<=a['groundKg']+tol and hi.sum()>=a['groundKg']-tol;n+=5
            assert np.isclose(lo[1],b['retainedSnowLowerKg'],rtol=1e-12,atol=1e-5) and np.isclose(hi[1],b['retainedSnowUpperKg'],rtol=1e-12,atol=1e-5);n+=2
    print('PASS',n,'static checks; source/archive integrity, exact event stage stocks, chronology, route balance and report consistency')
if __name__=='__main__':run()
