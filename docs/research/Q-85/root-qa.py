"""Heldout coupled actual finite trajectory, independent book and local high/low edge tests."""
import model as m,numpy as np,json,hashlib
from pathlib import Path
r,x,ev=m.run(scenario='cold_contact',wfrac=.07,seconds=1577.,dt=211.,high=True,order='HRS')
mesh,z,*_=m.base.setup('cold_contact',.07);a=mesh.area.astype(np.longdouble);v={k:np.asarray(p,np.longdouble) for k,p in x.items()}
def Bk(q,s,w):
 J=m.p.rotation*mesh.radius**2*(1-mesh.xyz[:,2].astype(np.longdouble)**2)*(q[:,0]+s[:,0])+mesh.radius*(mesh.xyz[:,0]*q[:,2]-mesh.xyz[:,1]*q[:,1])+s[:,3]+w
 return np.array([a@(q[:,0]-q[:,5]),a@(q[:,5]+s[:,0]),a@(q[:,4]+s[:,1]+s[:,2]+m.p.g*z*s[:,0]),a@J])
i=Bk(v['q0'],v['s0'],np.zeros(mesh.n));i[2]+=a@(v['ASR']-v['OLR']);f=Bk(v['q'],v['s'],v['wall']);err=float(np.max(abs(i-f)/np.maximum(1,abs(i))))
# All never-active edges must have bitwise zero accumulated correction.
zcount=0
for event in ev:
 mask=event['horizontal_gate_positive']==0
 assert np.count_nonzero(event['horizontal_correction'][mask])==0
 zcount+=int(mask.sum())
assert err<1e-12 and r['stats']['highGateViolations']==r['stats']['highLowFluxViolations']==0
out=dict(config=r['config'],globalLedger=err,zeroNeverActiveEdgeEvents=zcount,highPositiveEdges=r['stats']['highPositiveEdges'],highZeroEdges=r['stats']['highZeroEdges'],frozenEntropyChecked=r['stats']['entropyChecked'],frozenEntropySkipped=r['stats']['entropySkipped'],phaseEntropyValid=r['stats']['phaseAuditValid'],vapor=r['final']['vaporKg'],ice=r['final']['iceKg'],wind=r['final']['rmsWind'],sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
