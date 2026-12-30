"""Matched active high-order Q43 transport, exact same finite radiation/source interface."""
from model import *
import hashlib,time
active=load('q43_coupled_high',HERE.parent/'active/core.py')

def case(horizontal,dt=120,seconds=7200):
 m=Mesh(1);p=Parameters();x,y,z=m.xyz.T;d=636/p.g;u=12*np.cross([0,0,1.],m.xyz)
 w=.05+.018*x;q=phase(state(d+w,190+1.5*y,w,w,m,p,u),p);s=initial_surface(.03+.01*z,195+5*x,200,m,p,4e4,2e5)
 A=m.area/m.area.sum();var=lambda q: float(A@((q[:,5]-A@q[:,5])**2))
 v0=var(q);a,b,out=run(q,s,m,p,seconds,dt,horizontal=horizontal)
 assert max(np.array(out['maxres'][:3])/np.maximum(1,np.abs(out['start'][:3])))<3e-11 and out['J_relative']<3e-11 and out['clamps']==0
 out['variance_ratio']=var(a)/v0;out['variance_initial']=v0;out['variance_final']=var(a);out['cells']=m.n
 return a,b,out
if __name__=='__main__':
 a,b,r=case(horiz.run);aa,bb,rr=case(active.run)
 out=dict(core_sha256=hashlib.sha256((HERE.parent/'active/core.py').read_bytes()).hexdigest(),Q41=r,Q43=rr,final_max_delta=dict(water=float(np.max(abs(a[:,5]-aa[:,5]))),surface=float(np.max(abs(b[:,0]-bb[:,0]))),temperature=float(np.max(abs(quantities(a,Parameters())[2]-quantities(aa,Parameters())[2])))))
 (HERE/'candidate.json').write_text(json.dumps(out,indent=2)+'\n')
 print(out['core_sha256'],r['variance_ratio'],rr['variance_ratio'],out['final_max_delta'],rr['maxres'],rr['J_relative'],flush=True)
