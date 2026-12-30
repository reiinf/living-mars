"""Finite conditional endpoint statistics by sampled solar-transition groups."""
from pathlib import Path
import model as m,json
import numpy as np
P=Path(__file__).parent
R=json.loads((P/'results.json').read_text());out=[]
for c in R['cases']:
 cfg=c['config'];mesh,z,qi,si,*_=m.base.setup(cfg['scenario'],cfg['wfrac']);A=mesh.area
 with np.load(P/c['archives'][0]['file']) as f:x={k:f[k] for k in f.files}
 sig,u,T,_,W,V,D,I,_,_,L=m.q66.quantities(x['q'],m.p,z);Ts,Td,Ls=m.ground.surface_decode(x['s'],m.p,m.base.CS,m.base.CD);speed=np.linalg.norm(u,axis=1)
 groups={'dawn':x['dawn']>0,'dusk':x['dusk']>0,'alwaysDay':(x['dawn']==0)&(x['dusk']==0)&(x['lightStart']>0),'alwaysNight':(x['dawn']==0)&(x['dusk']==0)&(x['lightStart']==0)}
 assert np.all(sum(v.astype(int) for v in groups.values())==1)
 stats={}
 for key,sel in groups.items():
  a=A[sel];area=a.sum();assert area>0
  avg=lambda q:float(a@q[sel]/area)
  stats[key]=dict(cells=int(sel.sum()),areaFraction=float(area/A.sum()),airTK=avg(T),surfaceTK=avg(Ts),vaporKg=float(a@V[sel]),iceKg=float(a@I[sel]),rmsWind=float(np.sqrt(avg(speed**2))),evaporatedKg=float(a@x['evaporated'][sel]),settledIceKg=float(a@x['ice_settled'][sel]),remainingGroundWaterKg=float(a@x['s'][sel,0]),cloudEndCells=int(np.count_nonzero((I[sel]+L[sel])>1e-10)),everCloudCells=int(np.count_nonzero(x['maxCloud'][sel]>1e-10)))
 out.append(dict(case=c['case'],groups=stats,initialWetCells=int(np.count_nonzero(si[:,0]>0)),finalWetCells=int(np.count_nonzero(x['s'][:,0]>0)),exhaustedInitiallyWetCells=int(np.count_nonzero((si[:,0]>0)&(x['s'][:,0]==0))),maxCloudKgM2=float(x['maxCloud'].max()),cpuPerMacro=c['cpu']/len(c['records']),cpuPerHStage=c['cpu']/c['stats']['stages'],cpuNote='whole Q91 evolution CPU including S/R/H and callbacks, excludes Q97 after-the-run audit'))
(P/'diagnostics.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(json.dumps(out,indent=2))
