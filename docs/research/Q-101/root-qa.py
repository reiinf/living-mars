"""Finite two-layer heldout with real selected geometry and nonuniform physical forcing."""
import model as m,numpy as np,hashlib,json
from pathlib import Path
mesh,z,dry,T,bank,support,ids=m.inputs();j=int(ids[np.argsort(bank[ids])[-2]]);T=T[j].copy();T[1]=205.
q,s=m.init(dry[j],T,bank[j],.31)
# Direct extensive H+G total from layer enthalpy and fixed terrain gauge.
def B(q,s):
 D=(q[:,0]-q[:,5]).sum();W=q[:,5].sum()+s[0,0]
 return np.array([D,W,q[:,4].sum()+s[0,1]+s[0,2]+m.g*z[j]*(D+W)],np.longdouble)
before=B(q,s);net=0.;fall=0.;maxe=0.;I0=float(q[1,5]-q[1,6]-q[1,7])
for h,S in [(71.,220.),(59.,0.),(37.,180.)]:
 q,s,f,r,err,pr=m.step(q,s,z[j],h,S,.23,mix=2e-5,fall=1.5e-4,k=2e-7,settle=1e-5)
 net+=f['ASR']-f['OLR'];fall+=f['ice_fall'];maxe=max(maxe,err)
after=B(q,s);target=before.copy();target[2]+=net;rel=float(np.max(abs(after-target)/np.maximum(1,abs(before))))
assert rel<1e-12
out=dict(cell=j,seconds=167,initialUpperIceKgM2=I0,finalUpperIceKgM2=float(q[1,5]-q[1,6]-q[1,7]),actualFallKgM2=float(fall),ledgerRel=rel,interfaceLedgerJm2=float(maxe),sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
