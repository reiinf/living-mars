"""Independent absolute angular-momentum and inertial-energy book, heldout upper-layer pulse with opposite spin."""
import experiment as e
import numpy as np, json, hashlib
from pathlib import Path
w=-e.OMEGA
m,z,s,T,u=e.setup(3,True,Ueq=-7.,eps=-.0025,layer=1,omega=w)
def book(s,T,u):
    east=(m.xyz[:,0,None]*u[:,:,1]-m.xyz[:,1,None]*u[:,:,0])*m.radius
    # Euclidean cross-product axial angular momentum, planetary term from x²+y².
    J=np.sum((m.area[:,None]*s*(east+w*m.radius**2*np.sum(m.xyz[:,:2]**2,axis=1)[:,None])).astype(np.longdouble),axis=0)
    E=np.sum((m.area[:,None]*e.geom(s,T,u,z)['E']).astype(np.longdouble))
    return J,E,E+w*sum(J)
J0,E0,I0=book(s,T,u);tau=np.zeros(2,np.longdouble);inter=np.zeros(2,np.longdouble);local=0.;peak=0.;M0=m.area@s
for k in range(24):
    a,b,c,d=e.step(s,T,u,z,m,25.,w)
    # Independent explicit scatter of actual shared face flux, plus both slopes.
    Q=m.area[:,None]*e.Jdensity(m,s,u,w)
    F=25*(d['FJP']+d['FJA']);S=25*(d['St']+d['Si'])
    np.add.at(Q,m.l,-F+S/2);np.add.at(Q,m.r,F+S/2)
    err=np.max(abs(Q-m.area[:,None]*e.Jdensity(m,a,c,w)) / (m.area[:,None]*a*m.radius*300))
    local=max(local,float(err));s,T,u=a,b,c
    tau+=d['torque'][0];inter+=d['torque'][1];peak=max(peak,float(np.max(np.linalg.norm(u,axis=2))))
J,E,I=book(s,T,u);sc=float(np.sum(M0)*m.radius*300)
out=dict(steps=24,level=3,omega=w,upperPulse=-.0025,peakWind=peak,localJ=local,layerJ=float(np.max(abs(J-J0-tau-inter))/sc),mass=float(np.max(abs(m.area@s-M0)/M0)),rotatingEnergy=float(abs(E-E0)/abs(E0)),inertialEnergy=float(abs(I-I0-w*sum(tau))/abs(I0)),terrainTorque=np.asarray(tau,float).tolist(),interfaceTorque=np.asarray(inter,float).tolist(),modelSha=hashlib.sha256(Path('experiment.py').read_bytes()).hexdigest())
assert max(out[k] for k in ('localJ','layerJ','mass','rotatingEnergy','inertialEnergy'))<1e-12
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
