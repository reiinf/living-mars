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
    j=read('continue-index.json');prior=json.loads((P.parent/'Q-215/continue-index.json').read_text());last=prior['chunks'][-1]
    assert j['sourceElapsed']==prior['elapsed'] and j['sourceSteps']==prior['steps'] and j['sourceCalendar']==[last['calendarIndex'],last['remainingMacro']];n+=3
    assert j['status']=='complete' and j['targetSols']==22 and len(j['chunks'])==22;n+=3
    with np.load(P.parent/'Q-215'/last['file'],allow_pickle=False) as a:before=a['states'][-1]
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
    assert j['comparisons'][-1]['Ls']>=90;n+=1
    v=read('summary.json');a=read('continue-verification.json');t=read('retention.json');p=read('pathway-verification.json')
    assert v['additionalSteps']==a['acceptedSteps']==steps-j['sourceSteps'];n+=1
    assert a['lastStateSha']==j['chunks'][-1]['sha'];n+=1
    assert abs(t['Q221']['south']['grossSnowKg']-p['south']['groundSnowKg'])<10;n+=1
    assert t['Q221']['south']['retainedSnowLowerKg']<=t['Q221']['south']['retainedSnowUpperKg'];n+=1
    assert abs(read('pressure.json')['globalNetPressurePa']-p['global_']['netGroundPressureContributionPa'])<1e-8;n+=1
    print('PASS',n,'static checks; source/archive byte integrity, chronology, route balance, report consistency; IX unchanged')
if __name__=='__main__':run()
