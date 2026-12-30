from model2 import *
import json,time
R=3389500.; O=7.088e-5; T=210.; SOL=88775.; U=20.; S=636/3.71;p=Parameters(temperature=T,rotation=O,drag=0.)
a=(U*U+2*O*R*U)/(2*p.cs2); from scipy.special import erf
zmean=np.sqrt(np.pi)*erf(np.sqrt(a))/(2*np.sqrt(a))
def norm(x,m):return np.sqrt(np.dot(m.area,x*x)/m.area.sum())
def metrics(q,out,m,z,p):
    def J(q):return np.sum(m.area*(R*np.cross(m.xyz,q[:,1:])[:,2]+O*R*R*q[:,0]*(1-m.xyz[:,2]**2)))
    def Jw(q):return np.sum(m.area*R*np.cross(m.xyz,q[:,1:])[:,2])
    return dict(wind_rms=norm(np.linalg.norm(out[:,1:]/out[:,0,None]-q[:,1:]/q[:,0,None],axis=1),m),
      density_rms=norm((out[:,0]-q[:,0])/q[:,0],m),absolute_J_error=float((J(out)-J(q))/J(q)),wind_J_error=float((Jw(out)-Jw(q))/Jw(q)),
      mass_error=float(np.dot(m.area,out[:,0]-q[:,0])/np.dot(m.area,q[:,0])),
      energy_change=float((energy(out,z,m,p)-energy(q,z,m,p))/energy(q,z,m,p)))
def steady(l,seconds,limited=True):
 m=Mesh(l,R); z=np.zeros(m.n);q=state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,U*np.cross([0,0,1],m.xyz))
 out,info=run(q,z,m,p,seconds,limited)
 return dict(cells=m.n,seconds=seconds,limited=limited,**metrics(q,out,m,z,p),**{k:v for k,v in info.items() if k!='energy_change'})
def acoustic(l):
 m=Mesh(l); pp=Parameters(rotation=0,drag=0);w=np.sqrt(2*pp.cs2)/R; a=1e-5;s=170.;t=.6/w;x=m.xyz[:,0]
 q=state(s*(1+a*x));out,info=run(q,np.zeros(m.n),m,pp,t)
 exact=a*x*np.cos(w*t);vel=-pp.cs2*a*np.sin(w*t)/(w*R)*(np.array([1.,0,0])-x[:,None]*m.xyz)
 e=np.dot(m.area,abs((out[:,0]/s-1)-exact))/np.dot(m.area,abs(exact))
 ev=np.dot(m.area,np.linalg.norm(out[:,1:]/out[:,0,None]-vel,axis=1))/np.dot(m.area,np.linalg.norm(vel,axis=1))
 return dict(cells=m.n,density_relative_L1=float(e),velocity_relative_L1=float(ev),steps=info['steps'])
if __name__=='__main__':
 m=Mesh(2); z=6000*m.xyz[:,0]-3000*m.xyz[:,2]; q=state(equilibrium(z,m,p,S));out,info=run(q,z,m,p,SOL)
 data={'rest_max_rel':float(np.max(abs(out-q))/np.max(q[:,0])),
 'steady':[steady(l,SOL) for l in (1,2,3,4)],'three_sol':[steady(l,3*SOL) for l in (2,3)],
 'acoustic':[acoustic(l) for l in (1,2,3,4)]}
 print(json.dumps(data,indent=2))
