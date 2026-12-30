from angular import *
import json
from scipy.special import erf
R=3389500.; OMEGA=7.088e-5; T=210.; C2=188.92*T; SOL=88775.; U=20.; S=636/3.71
a=(U*U+2*OMEGA*R*U)/(2*C2); zmean=np.sqrt(np.pi)*erf(np.sqrt(a))/(2*np.sqrt(a))
def bench(level,duration,shear):
 m=Mesh(level,R); r=m.xyz; A=m.area
 s=S*np.exp(-a*r[:,2]**2)/zmean; vel=U*np.cross([0.,0.,1.],r); q=state(s,vel)
 p=Parameters(temperature=T,rotation=OMEGA,drag=0.,shear_aware=shear)
 out,info=run(q,np.zeros(m.n),m,p,duration)
 err=np.sqrt(np.sum(A*np.sum((out[:,1:]/out[:,0,None]-vel)**2,axis=1))/A.sum())
 def wind(q):return np.sum(A*R*np.cross(r,q[:,1:])[:,2])
 return dict(cells=m.n,seconds=duration,shear=shear,rms_wind=err,relative_J=(info['J1']-info['J0'])/info['J0'],relative_wind_J=(wind(out)-wind(q))/wind(q),mass=float(np.sum(A*(out[:,0]-q[:,0]))/np.sum(A*q[:,0])),**info)
if __name__=='__main__':
 print(json.dumps([bench(l,SOL,s) for l in [1,2,3,4] for s in [False,True]]+[bench(3,3*SOL,s) for s in [False,True]],indent=2))
