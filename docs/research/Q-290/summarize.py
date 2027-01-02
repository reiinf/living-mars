"""Aggregate actual native runs and matched accepted times, no extrapolated outcomes."""
from pathlib import Path
import hashlib,json,numpy as np,re
P=Path(__file__).resolve().parent;D=P.parent
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
R={a['name']:a for f in P.glob('*.json') if f.name not in ('verification.json','contact-results.json','summary.json') for a in [json.loads(f.read_text())]}
def trial(a):
 return float(re.search(r'trial=([0-9.]+)K',a['failure']['error'])[1]) if a['failure'] and 'trial=' in a['failure']['error'] else None
checks=[]
for n,r in sorted(R.items()):
 if not n.startswith('checkpoint-') or r['mode']!='joint':continue
 split=R[n.replace('-joint-','-split-')];assert r['origin']==split['origin'];z=np.load(P/r['file']);assert sha(P/r['file'])==r['sha']
 checks.append(dict(parent=r['origin']['parent'],dt=int(n.split('-')[-1]),oldGuard=r['origin']['parentPriorGuard'],initialDry=float(z['initialDiag'][0,4]),splitAcceptedSeconds=split['seconds'],jointAcceptedSeconds=r['seconds'],splitTrialK=trial(split),jointTrialK=trial(r),splitLastDryK=split['finalHotDiag'][4],jointLastDryK=r['finalHotDiag'][4],jointFinalPoreK=r['finalHotDiag'][1],jointFinalSurfaceK=r['finalHotDiag'][0]))
mesh=[];matched=[]
for fraction,key in [(.25,'deep-quarter'),(.5,'deep-half')]:
 rows=[r for n,r in sorted(R.items())if n.startswith(key+'-joint-dz')]
 if not rows:continue
 common=min(r['steps']for r in rows)
 for r in rows:
  z=np.load(P/r['file']);assert sha(P/r['file'])==r['sha'];src=r['sources'][0];mesh.append(dict(name=r['name'],fraction=fraction,dryCells=len(z['Cdeep0']),dryCellThicknessM=src['bottomDz'],contactConductance=src['connect'],duration=r['seconds'],maxDryK=r['maxDry'],trialRejectedK=trial(r),sourceOut=r['sourceDelivered'],finalSurfaceK=r['finalHotDiag'][0],finalPoreK=r['finalHotDiag'][1],initialImpliedFaceK=float(z['initialDiag'][0,-1]),finalImpliedFaceK=r['finalHotDiag'][-1]))
  if common:matched.append(dict(name=r['name'],sameTime=float(z['t'][common-1]),sourceOut=float(z['initialParts'][0]-z['parts'][common-1,0]),hotDryK=float(z['diag'][common-1,0,4]),surfaceK=float(z['diag'][common-1,0,0]),poreK=float(z['diag'][common-1,0,1]),faceK=float(z['diag'][common-1,0,-1])))
summary=dict(cases=len(R),acceptedSteps=sum(r['steps']for r in R.values()),nativeTileSteps=sum(r['steps']*len(r['weights'])for r in R.values()),atomicFailures=sum(r['failure']is not None for r in R.values()),checkpointChecks=checks,mesh=mesh,matchedMesh=matched,zeroSourceControl=R.get('no-source-joint',{}).get('sha'))
(P/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(json.dumps(summary,indent=2))
