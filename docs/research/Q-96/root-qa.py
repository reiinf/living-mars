"""Actual signed rotation, non-divisible interval, independent extensive book."""
import model as m,numpy as np,hashlib,json
from pathlib import Path
w=-m.OMEGA
r=m.run(seconds=311.,dt=37.,level=3,U=9.6,omega=w,day=306.)
mesh,z,*_=m.q84.setup(3,False,9.6,omega=w)
a=mesh.area.astype(np.longdouble);v={k:np.asarray(p,np.longdouble) for k,p in r['spatial'].items()}
def Bk(s,T,u,Ts,Td):
 J=s*(mesh.radius*(mesh.xyz[:,0,None]*u[:,:,1]-mesh.xyz[:,1,None]*u[:,:,0])+w*mesh.radius**2*np.sum(mesh.xyz[:,:2]**2,axis=1)[:,None])
 Pi=m.G*s[:,1];h=m.R/m.G*T[:,0]*np.log(s.sum(1)/s[:,1])
 E=m.CP*s*T+.5*s*np.sum(u*u,axis=2)+m.G*z[:,None]*s+np.column_stack((-Pi*h,Pi*h))
 return a@s,a@E,a@J,a@(m.CS*Ts+m.CD*Td)
M0,E0,J0,G0=Bk(v['s0'],v['T0'],v['u0'],v['Ts0'],v['Td0']);M,E,J,G=Bk(v['s'],v['T'],v['u'],v['Ts'],v['Td'])
net=a@(v['ASR']-v['OLR']);W=a@(v['sourceWork']+v['dynamicWork']);heat=a@v['layerHeat'];tau=np.asarray(r['interfaceTorque'],np.longdouble)
dr=sum(E-E0)+G-G0
out=dict(config=r['config'],mass=float(np.max(abs(M-M0)/M0)),layerE=float(np.max(abs(E-E0-heat-np.array([-W,W])))/abs(sum(E0)+G0)),totalE=float(abs(dr-net)/abs(sum(E0)+G0)),absoluteJ=float(np.max(abs(J-J0-tau))/abs(J0).sum()),inertialE=float(abs(dr-net+w*sum(J-J0))/abs(sum(E0)+G0+w*sum(J0))),netTOAJ=float(net),sourceWork=float(a@v['sourceWork']),dynamicWork=float(a@v['dynamicWork']),windDriftRms=r['history'][-1]['windDriftRms'],sourceSHA=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
assert max(out[k] for k in ('mass','layerE','totalE','absoluteJ','inertialE'))<1e-12
assert max(out['windDriftRms'])>1e-7
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out)
