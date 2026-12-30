from baselines import *
from dataclasses import replace
def acoustic_long(l,scheme,phase):
 m=Mesh(l,R); pp=replace(p,rotation=0,shear_aware=(scheme=='q33shear')); w=np.sqrt(2*pp.cs2)/R; a=1e-5;s=170.;t=phase/w;x=m.xyz[:,0];q=state(s*(1+a*x));solver=run if scheme=='q35' else original_run
 out,info=solver(q,np.zeros(m.n),m,pp,t)
 exact=a*x*np.cos(phase);vel=-pp.cs2*a*np.sin(phase)/(w*R)*(np.array([1.,0,0])-x[:,None]*m.xyz)
 e=np.dot(m.area,abs((out[:,0]/s-1)-exact))/np.dot(m.area,abs(exact));ev=np.dot(m.area,np.linalg.norm(out[:,1:]/out[:,0,None]-vel,axis=1))/np.dot(m.area,np.linalg.norm(vel,axis=1))
 return dict(case='acoustic',scheme=scheme,cells=m.n,phase=phase,seconds=t,density_relative_L1=float(e),velocity_relative_L1=float(ev),steps=info['steps'])
def rest(l,scheme,days):
 m=Mesh(l,R);pp=replace(p,shear_aware=(scheme=='q33shear'));z=6000*m.xyz[:,0]-3000*m.xyz[:,2];q=state(equilibrium(z,m,p,S));solver=run if scheme=='q35' else original_run
 out,info=solver(q,z,m,pp,days*SOL)
 return dict(case='rest',scheme=scheme,cells=m.n,sols=days,density_max_rel=float(max(abs((out[:,0]-q[:,0])/q[:,0]))),speed_max=float(max(np.linalg.norm(out[:,1:]/out[:,0,None],axis=1))),steps=info['steps'],mass_error=float(m.area@(out[:,0]-q[:,0])/(m.area@q[:,0])))
if __name__=='__main__':
 scheme=sys.argv[1];l=int(sys.argv[2]);days=int(sys.argv[3])
 for phase in (.6,2*np.pi+.6):print(json.dumps(acoustic_long(l,scheme,phase)),flush=True)
 print(json.dumps(rest(l,scheme,days)),flush=True)
