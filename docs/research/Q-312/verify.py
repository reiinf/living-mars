"""Independent read-only raw archive validation, no model imports. Verify
controller decisions from archived coarse/fine states and declared metric,
not pressure signs. Reconstruct physical inventories, time and pressure."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).parent.resolve();root=P.parents[2]
def H(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def J(p):return json.loads(Path(p).read_text())
def run():
 cfg=J(P/'config.json');r=J(P/'results.json');src=P.parent/'Q-303';di=J(src/'continue-index.json')
 assert r['configSha']==H(P/'config.json') and r['sourceIndexSha']==H(src/'continue-index.json')
 c=di['chunks'][cfg['sourceSol']-1];assert r['sourceCheckpointSha']==H(src/c['file'])==c['sha']=='3b987b40084ef5ce31c5f8c198c110f2d268c98beb1fd306e203cce566d13872'
 with np.load(src/c['file'],allow_pickle=False)as f:s=f['states'];rec=f['records']
 W=(np.sin(np.deg2rad(np.arange(-80,91,10)))-np.sin(np.deg2rad(np.arange(-90,81,10))))/2;G=3.71
 floors=np.array(cfg['stockFloors'])
 n=4;decisions=0;worstBook=0.;worstE=0.;rows=[];cases=0
 wins={x['name']:x for x in r['windows']}
 for x in cfg['windows']:
  w=wins[x['name']];i=x['startLocalStep'];assert w['sourceLocalStep']==i and w['sourceGlobalStep']==int(rec[i,4]) and w['forcingIndex']==int(rec[i,2])==int(rec[i+1,2]);assert w['openingSha']==hashlib.sha256(s[i].tobytes()).hexdigest();n+=4
 expected={(win['name'],'fixed',float(h)) for win in cfg['windows'] for h in (cfg['fixedHEvent']if win['name']=='trigger' else cfg['fixedHControls'])}|{(win['name'],'adaptive',float(eps))for win in cfg['windows'] for eps in cfg['adaptiveRelativeTolerances']}
 assert {(c['window'],c['mode'],c['parameter'])for c in r['cases']}==expected;n+=1
 for case in r['cases']:
  w=wins[case['window']];i=w['sourceLocalStep'];file=P/case['file'];assert H(file)==case['sha'];n+=1
  with np.load(file,allow_pickle=False)as a:
   states=a['states'];steps=a['steps'];assert np.array_equal(states[0],s[i]);assert np.isfinite(states).all() and (states[:,:,[0,1,2,4,5,6,9]]>=0).all();n+=3
   assert steps.shape==(len(states)-1,5) and len(steps)==case['acceptedSteps'];n+=2
   p=G*(states[:,:,[0,1,2,4,5,6]].sum(2)@W)
   C=states[:,:,[0,2,4,6,9]].sum(2)@W;I=states[:,:,[1,5]].sum(2)@W;E=states[:,:,[3,7,8]].sum(2)@W
   dm=max(float(np.max(abs(C-C[0]))),float(np.max(abs(I-I[0]))));de=np.diff(E)-steps[:,2];worstBook=max(worstBook,dm);worstE=max(worstE,float(np.max(abs(de),initial=0)))
   assert dm<1e-8 and np.max(abs(de),initial=0)<2e-6 and np.max(abs(E-E[0]-np.r_[0,np.cumsum(steps[:,2])]))<2e-4;n+=3*len(steps)+1
   assert np.max(abs(steps[:,3]-p[:-1]),initial=0)<1e-9 and np.max(abs(steps[:,4]-p[1:]),initial=0)<1e-9;n+=2*len(steps)
   if len(steps):
    assert steps[0,0]==0 and np.all(steps[:,1]>0) and np.all(steps[:,1]<=1200)
    assert np.array_equal(steps[1:,0],steps[:-1,0]+steps[:-1,1]);n+=len(steps)+2
    assert abs(float(steps[-1,0]+steps[-1,1])-case['coveredSeconds'])<1e-9;n+=1
   else:assert case['coveredSeconds']==0;n+=1
   assert case['coveredSeconds']<=cfg['windowSeconds'] and (case['status']=='complete')==(case['coveredSeconds']==cfg['windowSeconds']);n+=2
   dp=np.diff(p);# Physical sign is diagnostic only; not used in acceptance.
   assert abs(float(p[-1]-p[0])-case['totalDeltaPa'])<1e-9 and int(np.sum(dp<0))==case['negativeSteps'];n+=2
   assert float(states[-1,-1,9])==case['finalN85KgM2'] and float(states[-1,-2,9])==case['finalN75KgM2'];n+=2
   if case['mode']=='fixed':
    assert np.all(steps[:,1]==case['parameter']);n+=len(steps)
    if case['parameter']==1200:assert np.array_equal(states,s[i:i+3]) and case['archivedBaselineExact'];n+=2
   else:
    t=case['trials'];assert len(t)==len(a['trialOpening'])==len(a['trialFull'])==len(a['trialHalf'])==len(a['trialFine']);n+=4
    accepted=[];eps=case['parameter']
    for k,row in enumerate(t):
     open_=a['trialOpening'][k];co=a['trialFull'][k];mid=a['trialHalf'][k];fi=a['trialFine'][k];flags=row['success'];h=row['h'];si=row['acceptedStart']
     assert np.array_equal(open_,states[si]);assert h>=cfg['minParentH'] and h<=cfg['maxParentH'];n+=3
     if all(flags):
      # Calculate symmetric error independently; no pressure or sign here.
      ratio=np.abs(co-fi)/(floors[None,:]+np.maximum(np.abs(co),np.abs(fi)))
      err=float(ratio.max());ix=np.unravel_index(np.argmax(ratio),ratio.shape)
      assert err==row['metric'] and list(ix)==row['maxIndex'];n+=2
      acceptedByMetric=err<=eps
     else:
      assert row['metric'] is None;acceptedByMetric=False;n+=1
     want='acceptFine' if acceptedByMetric else ('failClosed' if h<=cfg['minParentH'] else 'split')
     assert row['decision']==want;decisions+=1;n+=1
     if want=='acceptFine':
      assert np.array_equal(states[si+1],mid) and np.array_equal(states[si+2],fi);n+=2
      assert np.array_equal(steps[si:si+2,:2],[[row['t'],h/2],[row['t']+h/2,h/2]]);n+=2
      accepted.extend([si,si+1])
    assert sorted(accepted)==list(range(len(steps)));n+=len(steps)+1
   cases+=1;rows.append(dict(window=case['window'],mode=case['mode'],parameter=case['parameter'],checks=n,coveredSeconds=case['coveredSeconds'],negativeSteps=int(np.sum(dp<0)),totalDeltaPa=float(p[-1]-p[0])))
 assert cases==len(expected)
 out=dict(scope="independent raw state/decision/conservation check; controller acceptance never uses pressure sign",checks=n,decisionChecks=decisions,caseCount=cases,maxWeightedMassResidualKgM2=worstBook,maxWeightedStepEnergyResidualJm2=worstE,sourceIndexSha=r['sourceIndexSha'],rows=rows)
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('PASS',n,'checks',decisions,'decisions',cases,'cases',worstBook,worstE)
if __name__=='__main__':run()
