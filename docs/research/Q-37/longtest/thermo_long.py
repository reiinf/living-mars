from baselines import *
from dataclasses import replace
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'core'))
sys.path.insert(0,str(root/'tracer'))
import thermo as th
from shared import Ledger
pp=th.Parameters()
def avail(q,m,p,z,T0=T):
 s,u,t,P=th.vars(q,p,z);sm=m.area@s/m.area.sum()
 return float(m.area@(s*(.5*np.sum(u*u,axis=1)+p.cp*(t-T0-T0*np.log(t/T0)))+p.R*T0*(s*np.log(s/sm)-s+sm)))
def pools(q,m,p,z):
 s,u,t,P=th.vars(q,p,z)
 return np.array([m.area@(s*.5*np.sum(u*u,axis=1)),m.area@(s*p.cp*t),m.area@(s*p.g*z)])
def bench(l,days,case,scheme='q37'):
 if scheme=='q35energy':
  import importlib.util
  sp=importlib.util.spec_from_file_location('q35energy',root.parent/'Q-35'/'energy-sphere'/'model.py')
  solver=importlib.util.module_from_spec(sp);sys.modules[sp.name]=solver;sp.loader.exec_module(solver)
 else:solver=th
 m=th.Mesh(l,R);z=np.zeros(m.n);x=m.xyz[:,0]
 q=th.state(S*np.exp(-a*m.xyz[:,2]**2)/zmean,T,m,pp,U*np.cross([0,0,1],m.xyz),z)
 if case=='rest':
  z=6000*x-3000*m.xyz[:,2];q=th.state(equilibrium(z,m,p,S),T,m,pp,z=z)
 if case=='forced':
  x=x-m.area@x/sum(m.area)
  y=m.xyz[:,1]-m.area@m.xyz[:,1]/sum(m.area)
  def Q(t):return .1+2*(x*np.cos(2*np.pi*t/SOL)+y*np.sin(2*np.pi*t/SOL))
 else:Q=None
 q0=q.copy();A0=avail(q0,m,pp,z);steps=0;elapsed=time.monotonic();cpu=time.process_time();heat=0.;peak=0.;minT=float('inf');retries=0
 E0=m.area@q0[:,4];p0=pools(q0,m,pp,z)
 ledger=Ledger(q[:,0]*m.area, .001+.0009*np.sin(4*m.xyz[:,2]))
 def var_metrics(q):
  return np.column_stack((q[:,0],q[:,1:4]))
 for day in range(1,days+1):
  offset=(day-1)*SOL
  hf=None if Q is None else lambda t:Q(t+offset)
  if scheme=='q35energy':
   out,info=solver.run(q,m,pp,SOL,heat=hf)
  else:
   out,info=solver.run(q,z,m,pp,SOL,heat=hf,on_step=ledger.callback,axial=(scheme=='q37axial'))
  q=out;steps+=info['steps'];heat+=info['heat_J'];minT=min(minT,info['minT']);peak=max(peak,info['peak_speed']);retries+=info.get('retries',0)
  if day in {1,3,5,10,20,30,days}:
   s,u,t,P=th.vars(q,pp,z);s0,u0,t0,P0=th.vars(q0,pp,z)
   k=metrics(var_metrics(q0),var_metrics(q),m,z,p) if case!='rest' else dict(density_max_rel=float(max(abs((s-s0)/s0))),speed_max=float(max(np.linalg.norm(u,axis=1))))
   e=float((m.area@q[:,4]-E0-heat)/E0);pf=pools(q,m,pp,z)
   k.update(dict(scheme=scheme,case=case,cells=m.n,sols=day,steps=steps,elapsed_s=time.monotonic()-elapsed,cpu_s=time.process_time()-cpu,retries=retries,peak_speed=peak,minT=minT,maxT=float(t.max()),temperature_rms=norm(t-t0,m),pressure_rms_Pa=norm((s-s0)*p.g,m),integrated_pressure_rms=norm(P-P0,m),
       mass_error=float(m.area@(s-s0)/(m.area@s0)),total_energy_residual=e,available_change=avail(q,m,pp,z)/A0-1 if case!='rest' else None,
       heat_J=heat,analytical_net_heat_residual=float((heat-(.1*sum(m.area)*day*SOL if Q else 0))/E0),kinetic_initial_J=float(p0[0]),kinetic_change_J=float(pf[0]-p0[0]),internal_change_J=float(pf[1]-p0[1]),potential_change_J=float(pf[2]-p0[2]),pool_residual=float((sum(pf-p0)-heat)/E0)))
   if scheme!='q35energy':k.update(dict(tracer=ledger.stats,tracer_min=float(ledger.ext[0].min()),tracer_steps=ledger.steps))
   print(json.dumps(k),flush=True)
if __name__=='__main__':bench(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4] if len(sys.argv)>4 else 'q37')
