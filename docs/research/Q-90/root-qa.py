"""Actual heldout negative spin, selected reference and upper perturbation."""
import experiment as e
import numpy as np,json,hashlib
from pathlib import Path
w=-e.OMEGA
m,z,s,T,u=e.b.setup(3,False,11.4,0.,omega=w)
ref=e.make_reference(m,z,s,T,u,w)
# Independently normalize each shared flux channel; pressure flux cannot mask mass residual.
F=ref['exact'].astype(np.longdouble);D=np.zeros((m.n,2,4),np.longdouble)
np.add.at(D,m.l,-F);np.add.at(D,m.r,F)
closure=float(np.max(np.max(abs(D),0)/np.maximum(1,np.max(abs(F),0))))
assert closure<1e-12
m,z,s,T,u=e.b.setup(3,False,11.4,-.004,layer=1,omega=w)
M0=m.area@s;J0=np.sum(m.area[:,None]*e.Jdensity(m,s,u,w),axis=0,dtype=np.longdouble)
E0=sum(m.area@e.geom(s,T,u,z)['E']);Jscale=sum(M0)*m.radius*300
tau=np.zeros(2,np.longdouble);local=0.;peak=0.;u0=u.copy()
for i in range(24):
 a,b,c,d=e.step(s,T,u,z,m,25.,ref)
 Q=m.area[:,None]*e.Jdensity(m,s,u,w)
 F=25*(d['FJP']+d['FJA']);S=25*d['Si']
 np.add.at(Q,m.l,-F+S/2);np.add.at(Q,m.r,F+S/2)
 err=np.max(abs(Q-m.area[:,None]*e.Jdensity(m,a,c,w))/(m.area[:,None]*a*m.radius*300))
 local=max(local,float(err));s,T,u=a,b,c;tau+=d['torque'];peak=max(peak,float(np.max(np.linalg.norm(u-u0,axis=2))))
J=np.sum(m.area[:,None]*e.Jdensity(m,s,u,w),axis=0,dtype=np.longdouble)
out=dict(steps=24,level=3,omega=w,referenceU=11.4,upperPulse=-.004,primitiveChannelClosure=closure,maxDrift=peak,localJ=local,layerJ=float(np.max(abs(J-J0-tau))/Jscale),mass=float(np.max(abs(m.area@s-M0)/M0)),energy=float(abs(sum(m.area@e.geom(s,T,u,z)['E'])-E0)/abs(E0)),interfaceTorque=np.asarray(tau,float).tolist(),sourceSHA=hashlib.sha256(Path('experiment.py').read_bytes()).hexdigest())
assert max(out[k] for k in ('localJ','layerJ','mass','energy'))<1e-12 and peak>1e-4
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
