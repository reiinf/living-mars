"""Independent finite radiation heldout, transparent dry gas and cold contact."""
import model as m,numpy as np,hashlib,json
from pathlib import Path
from math import isclose
T=np.array([170.3,247.8,301.9]); U=np.array([210.,267.,180.]);P=np.array([170.,12400.,34000.])
s,a,o,d,u,pr=m.single_lw(T,U,np.zeros(3),P,eps=.61)
B=.61*m.SIG*T**4
assert np.array_equal(a,np.zeros(3)) and np.array_equal(d,np.zeros(3))
assert np.array_equal(-s,B) and np.array_equal(o,B)
# Actual cold finite atmosphere with otherwise unchanged Q83 at a non-divisible interval.
r=m.run('spectral',scenario='cold_contact',seconds=211.,dt=137.)
mesh,z,*_=m.q83.base.setup('cold_contact',.1)
ar=mesh.area.astype(np.longdouble);v={k:np.asarray(p,np.longdouble) for k,p in r['spatial'].items()}
def Bk(q,s,w):
 J=m.p.rotation*mesh.radius**2*(1-mesh.xyz[:,2].astype(np.longdouble)**2)*(q[:,0]+s[:,0])+mesh.radius*(mesh.xyz[:,0]*q[:,2]-mesh.xyz[:,1]*q[:,1])+s[:,3]+w
 return np.array([ar@(q[:,0]-q[:,5]),ar@(q[:,5]+s[:,0]),ar@(q[:,4]+s[:,1]+s[:,2]+m.p.g*z*s[:,0]),ar@J])
i=Bk(v['q0'],v['s0'],np.zeros(mesh.n));i[2]+=ar@(v['ASR']-v['OLR']);f=Bk(v['q'],v['s'],v['wall']);err=float(np.max(abs(i-f)/np.maximum(1,abs(i))))
assert err<1e-12
out=dict(transparent3Exact=True,scenario='cold_contact',seconds=211.,dt=137.,globalLedger=err,netTOAJ=float(ar@(v['ASR']-v['OLR'])),vapor=r['final']['vaporKg'],ice=r['final']['iceKg'],wind=r['final']['rmsWind'],sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
