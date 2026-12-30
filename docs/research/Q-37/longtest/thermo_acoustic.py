from thermo_long import *
def acoustic(l,phase,axial=False):
 m=th.Mesh(l,R);p0=replace(pp,rotation=0);s=170.;x=m.xyz[:,0];eps=1e-5
 w=np.sqrt(2*p0.gamma*p0.R*T)/R;t=phase/w
 q0=th.state(s*(1+eps*x),T*(1+eps*x)**(p0.gamma-1),m,p0)
 q,info=th.run(q0,np.zeros(m.n),m,p0,t,axial=axial);ss,u,tt,P=th.vars(q,p0)
 den=eps*x*np.cos(phase);vel=-p0.gamma*p0.R*T*eps*np.sin(phase)/(w*R)*(np.array([1.,0,0])-x[:,None]*m.xyz)
 def L1(x,ex):return float((m.area@abs(x-ex))/(m.area@abs(ex)))
 return dict(cells=m.n,phase=phase,seconds=t,axial=axial,density_relative_L1=L1(ss/s-1,den),temperature_relative_L1=L1(tt/T-1,(p0.gamma-1)*den),pressure_relative_L1=L1(P/(p0.R*s*T)-1,p0.gamma*den),velocity_relative_L1=float((m.area@np.linalg.norm(u-vel,axis=1))/(m.area@np.linalg.norm(vel,axis=1))),energy_error=info['energy_relative_residual'],mass_error=info['mass_relative'],steps=info['steps'])
if __name__=='__main__':
 for phase in (.6,2*np.pi+.6):print(json.dumps(acoustic(int(sys.argv[1]),phase,'axial' in sys.argv)),flush=True)
