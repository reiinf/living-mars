"""Read-only independent follow-through check: exact inherited terminal states,
forcing/time and controller decisions; no sign-based acceptance."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).parent.resolve()
H=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
def J(p):return json.loads(Path(p).read_text())
def run():
 cfg=J(P/'config.json');f=J(P/'follow-config.json');r=J(P/'follow-results.json');d=J(P/'results.json')
 assert r['sourceResultsSha']==H(P/'results.json')
 src=P.parent/'Q-303';i=f['sourceFollowingLocalStep'];ix=J(src/'continue-index.json')
 with np.load(src/ix['chunks'][cfg['sourceSol']-1]['file'],allow_pickle=False) as a:hist=a['states'];records=a['records']
 assert r['followingForcingIndex']==int(records[i,2]) and records[i,1]==f['followingSeconds']
 priors={(x['mode'],x['parameter']):x for x in d['cases']if x['window']==f['window']}
 W=(np.sin(np.deg2rad(np.arange(-80,91,10)))-np.sin(np.deg2rad(np.arange(-90,81,10))))/2;G=3.71;floors=np.array(cfg['stockFloors']);n=3;dec=0;worstMass=0.;worstE=0.
 expected={(a['mode'],a['parameter'])for a in f['cases']};assert {(a['mode'],a['parameter'])for a in r['cases']}==expected;n+=1
 for a in r['cases']:
  p=priors[a['mode'],a['parameter']];assert p['file']==a['priorFile'] and H(P/p['file'])==p['sha']==a['priorSha'];n+=3
  with np.load(P/p['file'],allow_pickle=False)as z:start=z['states'][-1]
  assert H(P/a['file'])==a['sha'];n+=1
  with np.load(P/a['file'],allow_pickle=False)as z:
   s=z['states'];st=z['steps'];assert np.array_equal(s[0],start) and np.isfinite(s).all() and (s[:,:,[0,1,2,4,5,6,9]]>=0).all();n+=3
   assert len(st)==len(s)-1==a['acceptedSteps'];n+=2
   p0=G*(s[:,:,[0,1,2,4,5,6]].sum(2)@W);C=s[:,:,[0,2,4,6,9]].sum(2)@W;I=s[:,:,[1,5]].sum(2)@W;E=s[:,:,[3,7,8]].sum(2)@W
   dm=max(float(np.max(abs(C-C[0]))),float(np.max(abs(I-I[0]))));de=np.diff(E)-st[:,2];worstMass=max(worstMass,dm);worstE=max(worstE,float(np.max(abs(de),initial=0)))
   assert dm<1e-8 and np.max(abs(de),initial=0)<2e-6 and np.max(abs(E-E[0]-np.r_[0,np.cumsum(st[:,2])]))<2e-4;n+=3*len(st)+1
   assert np.max(abs(st[:,3]-p0[:-1]),initial=0)<1e-9 and np.max(abs(st[:,4]-p0[1:]),initial=0)<1e-9;n+=2*len(st)
   assert abs(float(p0[-1]-p0[0])-a['totalDeltaPa'])<1e-9 and int(np.sum(np.diff(p0)<0))==a['negativeSteps'];n+=2
   assert a['combinedNegativeSteps']==a['negativeSteps']+p['negativeSteps'] and abs(a['combinedTotalDeltaPa']-a['totalDeltaPa']-p['totalDeltaPa'])<1e-12;n+=2
   if len(st):assert st[0,0]==0 and np.array_equal(st[1:,0],st[:-1,0]+st[:-1,1]) and st[-1,0]+st[-1,1]==a['coveredSeconds'];n+=len(st)+2
   assert a['coveredSeconds']<=f['followingSeconds'] and (a['status']=='complete')==(a['coveredSeconds']==f['followingSeconds']);n+=2
   if a['mode']=='fixed':
    assert np.all(st[:,1]==a['parameter']);n+=len(st)
    if a['parameter']==1200:assert np.array_equal(s,hist[i:i+2]) and a['archivedBaselineExact'];n+=2
   else:
    accepted=[];eps=a['parameter']
    for k,row in enumerate(a['trials']):
     coarse,mid,fine=z['trialFull'][k],z['trialHalf'][k],z['trialFine'][k];h=row['h'];si=row['acceptedStart']
     assert np.array_equal(z['trialOpening'][k],s[si]);n+=1
     if all(row['success']):
      err=float(np.max(abs(coarse-fine)/(floors+np.maximum(abs(coarse),abs(fine)))))
      assert row['metric']==err;n+=1
      ok=err<=eps
     else:assert row['metric'] is None;ok=False;n+=1
     want='acceptFine' if ok else ('failClosed' if h<=cfg['minParentH']else 'split')
     assert row['decision']==want;dec+=1;n+=1
     if want=='acceptFine':
      assert np.array_equal(s[si+1],mid) and np.array_equal(s[si+2],fine) and np.array_equal(st[si:si+2,:2],[[row['t'],h/2],[row['t']+h/2,h/2]]);n+=3
      accepted.extend([si,si+1])
    assert sorted(accepted)==list(range(len(st)));n+=len(st)+1
 out=dict(scope="raw verification of exactly one subsequent forcing bracket; no modification to primary controller",checks=n,decisionChecks=dec,maxMassResidualKgM2=worstMass,maxStepEnergyResidualJm2=worstE,sourceResultsSha=r['sourceResultsSha'])
 (P/'follow-verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('PASS follow',n,dec,worstMass,worstE)
if __name__=='__main__':run()
