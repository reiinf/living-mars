"""Matched-time geometry/supply comparison using exact no-source Q188 archive."""
from pathlib import Path
import json,math,numpy as np
import verify as v
P=v.P;D=v.D
ref=np.load(D/'Q-188/none.npz');hot=np.load(D/'Q-188/large_hot.npz');sh=np.load(D/'Q-214/shallow-00.npz');src=v.src
sourceRadius=math.sqrt(float(src['area'])/math.pi);cellRadius=math.sqrt(float(v.A)/math.pi);alpha=src['lambdaSoil']/1.008e6;vel=np.linalg.norm(hot['Q'][0,:,1:4]/hot['Q'][0,:,0,None],axis=1)
geo=dict(actualCellAreaM2=float(v.A),sourceContactAreaM2=src['area'],contactFraction=src['fraction'],sourceVolumeM3=src['volume'],sourceExcessJ=src['sourceExcessJ'],conditionalSourceEquivalentDiskRadiusM=sourceRadius,conditionalCellEquivalentDiskRadiusM=cellRadius,thermalDiffusivityM2s=alpha,halfSpaceApprox=[dict(seconds=t,diffusionLength2sqrtAlphaT=2*math.sqrt(alpha*t),annularAreaFraction=(1+2*math.sqrt(alpha*t)/sourceRadius)**2-1)for t in (7200.,28800.,88775.)],actualOpeningAirSpeedMS=vel.tolist(),conditionalCellCrossingSeconds=2*cellRadius/float(vel[0]))
meta={}; rows=[]
for j in sorted(P.glob('*.json')):
 if j.name in ('verification.json','summary.json','restart-verification.json'):continue
 r=json.loads(j.read_text());name=r['name'];n=r['steps'];z=np.load(P/r['file']);dt=r['seconds'];f=r['f'];w=z['weights'];srcE=z['initialParts'][0]-z['parts'][-1,0];
 none,mb=v.ledger(*[ref['steps_'+k][n-1]for k in v.KEYS],1.,False)
 noTOA=float(ref['history'][:n,1].sum());
 perTile=[]
 for i in range(len(w)):
  pp,bb=v.ledger(*[z[k+str(i)][-1]for k in v.KEYS],f,r['source'] and i==0)
  perTile.append((w[i]*(pp[1:]-none[1:])).astype(float).tolist())
 diff=z['parts'][-1,1:]-none[1:];extraTOA=r['lastTOA']-noTOA;res=float(srcE+extraTOA-diff.sum()); assert abs(res)<3e-5,(name,res,srcE,extraTOA,diff)
 if r['index']==0: base={k:sh[k][n-1]for k in v.KEYS}; baseT=sh['history'][n-1];baseSurface=float(baseT[6]);basePore=float(baseT[9]);baseDry=float(base['TD'].max());baseSource=float(np.asarray(src['cap'])@(hot['T']-base['T']));
 else:base={k:hot['steps_'+k][n-1]for k in v.KEYS};baseT=hot['history'][n-1]; b=np.load(P/'full-deep.npz');baseSurface=float(b['diag'][n-1,0,0]);basePore=float(b['diag'][n-1,0,3]);baseDry=float(base['TD'].max());baseSource=float(np.asarray(src['cap'])@(hot['T']-base['T']));
 if not r['source']:
  baseSurface=float(np.load(P/'full-none.npz')['diag'][n-1,0,0]);basePore=float(np.load(P/'full-none.npz')['diag'][n-1,0,3]);baseDry=float(ref['steps_TD'][n-1].max());baseSource=0.
 row=dict(name=name,elapsed=dt,steps=n,f=f,tau_s=r['tau_s'],failure=r['failure'],sourceDelivered=srcE,extraTOA=extraTOA,residual=res,matchedNoSourceDifference=dict(zip(['dry','surface','pore','airNoKE','airKE','geo'],diff.astype(float))),perTileMatchedNoSourceDifference=perTile,matchedHomogenized=dict(surfaceK=baseSurface,poreK=basePore,dryMaxK=baseDry,delivered=baseSource),hotFinal=dict(surfaceK=r['finalTs'][0],poreK=r['finalTp'][0],dryMaxK=float(z['diag'][-1,0,8:13].max())),peakHotPoreK=r['maxTp'][0],mixNetEnergyIntoCool=r['mixNetEnergyIntoCool']);rows.append(row)
depthControls=[]
for mix in ('closed','mixed'):
 names=[f'quarter-{depth}-{mix}' for depth in ('shallow','deep')]
 if all((P/(n+'.npz')).exists() for n in names):
  zs=[np.load(P/(n+'.npz')) for n in names];n=min(len(a['t']) for a in zs);no=v.ledger(*[ref['steps_'+k][n-1]for k in v.KEYS],1.,False)[0]
  for name,z in zip(names,zs):
   source=float(z['initialParts'][0]-z['parts'][n-1,0]);dp=z['parts'][n-1,1:]-no[1:];depthControls.append(dict(name=name,seconds=float(z['t'][n-1]),sourceOut=source,poreReservoirExtra=float(dp[2]),poreReservoirExtraPctOfSource=float(100*dp[2]/source),dryExtra=float(dp[0]),airExtra=float(dp[3]),hotPoreT=float(z['diag'][n-1,0,3]),hotSurfaceT=float(z['diag'][n-1,0,0])))
meta=dict(scope='Same original finite cell, exact no-source time-matched stock comparison; no source-label tracer. Circle/halfspace and crossing are conditional scales, not geometry/calibrated mixing.',geometry=geo,rows=rows,depthMatchedControls=depthControls)
(P/'summary.json').write_text(json.dumps(meta,indent=2,allow_nan=False)+'\n')
for r in rows: print(r['name'],r['elapsed'],r['sourceDelivered'],r['extraTOA'],r['matchedNoSourceDifference'],r['mixNetEnergyIntoCool'],r['hotFinal'],r['matchedHomogenized'])
