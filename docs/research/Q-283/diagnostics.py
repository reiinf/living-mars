"""Finite energy response of zero-terminal-water cells, strictly same opening."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).parent
rows={}
for case in ('coarse','refined','carrier50'):
    path=P/f'{case}.npz'
    f=np.load(path);A=f['area'].astype(np.longdouble)
    a=f['a'];active=(f['W0']==0)&(f['W1']==0)&(a>0)&(~f['offGuard'])
    energy=f['actualEndE']-f['offE'];dtemp=f['endT']-f['offT']
    massres=a+f['x'];assert np.max(abs(massres[active]))<=1e-14
    assert np.max(abs(f['offX'][active]))==0
    assert np.max(abs(f['offW'][active]))==0
    assert np.all(f['endL'][active]==0) and np.all(f['offL'][active]==0)
    assert np.max(energy[active])<=1e-7
    assert np.max(abs(energy[active]-40000*dtemp[active]))<1e-6 # dry Cs only
    def total(x):return float(A@np.sum(x,dtype=np.longdouble,axis=0))
    M=total(np.where(active,a,0.));E=total(np.where(active,energy,0.))
    rows[case]=dict(archiveSha=hashlib.sha256(path.read_bytes()).hexdigest(),events=int(active.sum()),distinctCells=int(active.any(axis=0).sum()),arrivedAndReexportedKg=M,zeroResidueConditionalGroundEnergyDeltaJ=E,coolingPerArrivalJkg=-E/M,stageLocalGroundDeltaJm2=[float(energy[active].min()),float(energy[active].max())],stageLocalDeltaK=[float(dtemp[active].min()),float(dtemp[active].max())],allStageLocalGroundDeltaJ=total(np.where(~f['offGuard'],energy,0.)),maxMassResidualKgM2=float(np.max(abs(massres[active]))),massNoFallExactlyZero=True)
out=dict(scope='Same actual local opening, single Q45 step, no-fall matched control, no re-run trajectory. Stage sums double count same cell across times appropriately; not a prediction.',cases=rows)
(P/'thermal.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
