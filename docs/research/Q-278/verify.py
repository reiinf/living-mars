"""Read-only evidence verifier; full physical replay via reproduce.sh/audit.py."""
from pathlib import Path
import hashlib,json,numpy as np
P=Path(__file__).parent.resolve();root=P.parents[2]
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(f):return json.loads((P/f).read_text())
def run():
    n=0
    for k,v in read('manifest.json').items():assert sh(P/k)==v and (P/k).stat().st_size<800000;n+=2
    for k,v in read('sources.json').items():assert sh(root/k)==v;n+=1
    j=read('continue-index.json');prior=json.loads((P.parent/'Q-263/continue-index.json').read_text());last=prior['chunks'][-1]
    assert j['sourceElapsed']==prior['elapsed'] and j['sourceSteps']==prior['steps'] and j['sourceCalendar']==[last['calendarIndex'],last['remainingMacro']];n+=3
    assert j['status']=='complete' and j['targetSols']==22 and len(j['chunks'])==22;n+=3
    with np.load(P.parent/'Q-263'/last['file'],allow_pickle=False) as a:before=a['states'][-1]
    steps=j['sourceSteps'];lastTime=j['sourceElapsed'];by=read('route-index.json')
    for c,r in zip(j['chunks'],by):
        f=c.get('entryPrefix','');assert c['route']==r and sh(P/c['file'])==c['sha'] and sh(P/r['file'])==r['sha'];n+=3
        with np.load(P/c['file'],allow_pickle=False) as a:states=a[f+'states'];rec=a[f+'records'];stats=a[f+'stats']
        with np.load(P/r['file'],allow_pickle=False) as a:route=a[r['key']]
        assert np.array_equal(before,states[0]);n+=1
        assert np.array_equal(rec[:,4],np.arange(steps,steps+len(rec)));n+=len(rec)
        assert np.all(np.isfinite(states)) and np.all(np.isfinite(rec)) and np.all(np.isfinite(stats)) and np.all(np.isfinite(route));n+=4
        assert np.max(abs(np.diff(states[:,:,9],axis=0)-route[:,:,:,1:].sum((1,3))))<1e-9;n+=len(rec)*states.shape[1]
        assert float(rec[0,0])==lastTime and abs(c['end']-rec[-1,0]-rec[-1,1])<1e-7;n+=2
        steps+=len(rec);lastTime=c['end'];before=states[-1]
    assert steps==j['steps'] and lastTime==j['elapsed'];n+=2
    assert j['comparisons'][-1]['Ls']>=165;n+=1
    v=read('summary.json');a=read('continue-verification.json');t=read('retention.json');p=read('pathway-verification.json')
    assert v['additionalSteps']==a['acceptedSteps']==steps-j['sourceSteps'];n+=1
    assert a['lastStateSha']==j['chunks'][-1]['sha'];n+=1
    assert abs(t['Q278']['south']['grossSnowKg']-p['south']['groundSnowKg'])<10;n+=1
    assert t['Q278']['south']['retainedSnowLowerKg']<=t['Q278']['south']['retainedSnowUpperKg'];n+=1
    a3=read('provenance.json');assert a3['labels']==['openingStock','solidSnow','directFrost'];n+=1
    for scope in ('Q278','Q263_to_Q278','Q215_to_Q278'):
        for reg in ('north','south','global_'):
            a=a3[scope][reg];b=t[scope][reg];lo=np.array(a['lowerKg']);hi=np.array(a['upperKg']);tol=max(1e-5,a['groundKg']*1e-12);assert np.all(lo<=hi+1e-4) and lo.sum()<=a['groundKg']+tol and hi.sum()>=a['groundKg']-tol;n+=5
            assert np.isclose(lo[1],b['retainedSnowLowerKg'],rtol=1e-12,atol=1e-5) and np.isclose(hi[1],b['retainedSnowUpperKg'],rtol=1e-12,atol=1e-5);n+=2
    m=read('frost-margin.json')
    for win in m['windows']:
        src=json.loads((P.parent/f"Q-{win['version']}"/'continue-index.json').read_text())
        assert len(win['sols'])==len(src['chunks']);n+=1
        for sol,c in zip(win['sols'],src['chunks']):
            assert sol['sol']==c['sol'];n+=1
            for b in sol['bands']:
                assert b['valid']+b['outsideDomain']==c['steps'];n+=1
                if b['valid']:
                    assert 85<=b['surfaceKRange'][0]<=b['surfaceKRange'][1]<=200;n+=2
                    assert b['positiveRatioEndpoints']+b['negativeRatioEndpoints']<=b['valid'];n+=1
                else:assert 'surfaceMinusFrostPointKRange' not in b;n+=1
    cause=read('pressure-cause.json');assert len(cause['perSol'])==22;n+=1
    p_old=json.loads((P.parent/'Q-263/pressure.json').read_text());p_new=read('pressure.json')
    assert np.isclose(cause['priorGlobalPaPerSol'],p_old['globalNetPressurePa']/22,rtol=0,atol=1e-10) and np.isclose(cause['currentGlobalPaPerSol'],p_new['globalNetPressurePa']/22,rtol=0,atol=1e-10);n+=2
    assert abs(sum(cause['changeContributionsPaPerSol'])-cause['rateChangePaPerSol'])<1e-8;n+=1
    assert abs(sum(b['deltaTotalPaPerSol']for b in cause['bands'])-cause['rateChangePaPerSol'])<1e-8;n+=1
    for sol,c in zip(cause['perSol'],j['chunks']):
        assert sol['sol']==c['sol'] and abs(sol['globalPaChange']-sum(sol['pathsPressurePa']))<1e-8;n+=2
    tr=read('transitions.json');assert len(tr['perSol'])==22;n+=1
    assert sum(x['directLossPositiveHalfCount'] for x in tr['perSol'])==sum(x['positiveBankDirectLossHalfCount']for x in tr['bands']);n+=1
    assert sum(x['newPositiveHalfCount'] for x in tr['perSol'])==sum(x['bareBankNewPositiveHalfCount']for x in tr['bands']);n+=1
    assert (tr['firstPositiveBankDirectLoss'] is None)==(sum(x['directLossPositiveHalfCount']for x in tr['perSol'])==0);n+=1
    be=read('band-events.json');assert len(be['daily'])==22;n+=1
    assert be['previousTransitionsSha']==sh(P.parent/'Q-263/transitions.json');n+=1
    assert all(x['exactEndpoint'] and x['exactStats']for x in be['replay']);n+=2*len(be['replay'])
    assert sum(x['directLossPositive']for x in be['bands'])==sum(x['positiveBankDirectLossHalfCount']for x in tr['bands']);n+=1
    turn=read('pressure-turnover.json');assert len(turn['perSol'])==22;n+=1
    assert turn['previousWindow']['sourceSha']==sh(P.parent/'Q-263/continue-index.json');n+=1
    oldTurn=turn['previousWindow'];assert oldTurn['sourceEndpointContinuityExact'] and oldTurn['lastMacroReplayBounded'] and oldTurn['lastMacroReplayStockAbsMax']<1e-10 and oldTurn['lastMacroReplayEnergyAbsMax']<2e-6 and oldTurn['lastMacroReplayScalarAbsMax']<2e-7;n+=5
    assert all(x['exactEndpoint'] and x['exactScalarLedger']for x in turn['exactReplays']);n+=2*len(turn['exactReplays'])
    for row in turn['perSol']:assert abs(sum(row['pathsPa'])-row['deltaPa'])<1e-8;n+=1
    assert abs(sum(row['deltaPa']for row in turn['perSol'])-p_new['globalNetPressurePa'])<1e-8;n+=1
    branch=read('branch-verification.json');assert branch['currentCounts']=={k:sum(len(c[k])for c in j['chunks'])for k in ('repaired','phasefix','extensions')};n+=3
    assert branch['selectedReplaySteps']<=branch['distinctEventSteps'] and branch['selectedReplaySteps']<=branch['replayCap'];n+=2
    assert all(x['identicalEndpoint'] and x['identicalScalarLedger']for x in branch['replay']);n+=2*len(branch['replay'])
    assert abs(read('pressure.json')['globalNetPressurePa']-p['global_']['netGroundPressureContributionPa'])<1e-8;n+=1
    print('PASS',n,'static checks; source/archive byte integrity, chronology, route balance, report consistency; IX unchanged')
if __name__=='__main__':run()
