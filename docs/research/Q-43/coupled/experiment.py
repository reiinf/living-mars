from model import *
import time

def controls():
 p=Parameters(rotation=0);m=Mesh(0);d=636/p.g
 q=phase(state(d+.05,190,.05,.05,m,p),p);s=initial_surface(.03,195,200,m,p,4e4,2e5)
 # Actual local Q41 source: same single-column model should match with zero flow
 # when every cell shares the same forcing and starts identically.
 qr,sr=column.initial(d,190,.05,.05,195,.03,Cd=2e5,Td=200,p=p)
 ref=column.run(qr,sr,p,1200,120,k=3e-7,settle=1e-5,lat=45,lon=180)
 a,b,info=run(q,s,m,p,1200,120,k=3e-7,settle=1e-5,lat=45,lon=180)
 uniform_error=float(np.max(abs(a-np.array(ref['q']))));assert uniform_error<3e-6
 sref=np.array([ref['surface']['w'],ref['surface']['E'],ref['surface']['D'],0]);uniform_surface_error=float(np.max(abs(b-sref)));assert uniform_surface_error<3e-6
 # Closed dry simulation exactly equals horizontal run minus segmentation roundoff.
 p=Parameters();R=m.radius;B=horiz.balanced.equilibrium(m,p,12,190);S,U,T,_=horiz.balanced.vars(B,p);q=state(S,T,0,0,m,p,U)
 s=initial_surface(0,195,200,m,p,4e4,2e5)
 a,b,l=run(q,s,m,p,1800,120,k=0,settle=0,radiate=False)
 refq,refinfo=horiz.run(q,m,p,1800);err=np.max(abs(a-refq)/np.maximum(1,abs(q)))
 assert err<1e-10 and np.array_equal(b,s)
 # Isolated moving source: exact momentum/energy/J transfer for settling;
 # phase only changes vapour, does not alter any of these quantities.
 p=Parameters();u=16*np.cross([0,0,1.],m.xyz);q=phase(state(d+.07,190,.07,.07,m,p,u),p);s=initial_surface(.03,195,200,m,p,4e4,2e5)
 z=quantities(q,p);f=z[7]*(-np.expm1(-1e-5*300));mom=f[:,None]*u;E=f*(p.ci*z[2]+p.href+.5*np.sum(u*u,axis=1));a,b,l=exchange(q,s,m,p,300,4e4,2e5,0,1e-5)
 ee=np.max(abs(a[:,4]-q[:,4]+E));mm=np.max(abs(a[:,1:4]-q[:,1:4]+mom));jj=np.max(abs(b[:,3]-jrel(m,mom)))
 assert ee<1e-7 and mm<1e-10 and jj<1e-8
 before=inventory(q,s,m,p);after=inventory(a,b,m,p);res=abs(after-before)
 assert np.max(res/np.maximum(abs(before),1))<5e-14
 # Vapor only starts at rest: warm surface and unsaturated, no momentum addition.
 q=state(d+.005,205,.005,.005,m,p,u);s=initial_surface(.03,210,200,m,p,4e4,2e5)
 a,b,l=exchange(q,s,m,p,120,4e4,2e5,3e-7,0)
 assert np.all(l['sublimed']>0) and np.array_equal(a[:,1:4],q[:,1:4])
 # Strong exchange rejects sign reversal, no mutation.
 s=initial_surface(.3,210,200,m,p,4e4,2e5);oldq=q.copy();olds=s.copy()
 try:exchange(q,s,m,p,120,4e4,2e5,.001,0)
 except ValueError as ex:assert 'overshoot' in str(ex)
 else:raise AssertionError('stiff transfer was accepted')
 assert np.array_equal(q,oldq) and np.array_equal(s,olds)
 return dict(uniform_Q41_q_max_abs=uniform_error,uniform_Q41_s_max_abs=uniform_surface_error,dry_horizontal_max_relative=float(err),moving_isolated_oracle=[float(ee),float(mm),float(jj)],moving_inventory_residual=res.tolist(),sublimation_momentum_unchanged=True,stiff_rejection=True)

def run_uniform_q(m):
 p=Parameters(rotation=0);d=636/p.g;q=phase(state(d+.05,190,.05,.05,m,p),p);s=initial_surface(.03,195,200,m,p,4e4,2e5)
 return run(q,s,m,p,1200,120,lat=45,lon=180)[0]

def spatial(dt,p=Parameters(),seconds=7200,level=1,transport=True,opening_wind=12,dry_pressure=636,**kw):
 m=Mesh(level);x,y,z=m.xyz.T;d=dry_pressure/p.g
 if transport: u=opening_wind*np.cross([0,0,1.],m.xyz)
 else:u=None
 w=.05+.018*x
 q=state(d+w,190+1.5*y,w,w,m,p,u);s=initial_surface(.03+.01*z,195+5*x,200,m,p,4e4,2e5)
 a,b,out=run(q,s,m,p,seconds,dt,transport=transport,**kw)
 out['cells']=m.n
 assert max(np.array(out['maxres'][:3])/np.maximum(1,np.abs(out['start'][:3])))<3e-11 and out['J_relative']<3e-11
 assert out['clamps']==0
 return a,b,out
if __name__=='__main__':
 out={'controls':controls()};print(out['controls'],flush=True)
 for dt in (240,120,60):
  a,b,r=spatial(dt);out[str(dt)]=r;print(dt,r['maxres'],r['history'][-1],flush=True)
  if dt!=240:out[str(dt)]['refinement_abs_max']=[float(np.max(abs(quantities(a,Parameters())[2]-quantities(prev,Parameters())[2]))),float(np.max(abs(temperatures(b,Parameters(),4e4,2e5)[0]-temperatures(ps,Parameters(),4e4,2e5)[0]))),float(np.max(abs(a[:,5]-prev[:,5]))),float(np.max(abs(b[:,0]-ps[:,0])))]
  prev,ps=a,b
  (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
 a,b,out['gauge_base']=spatial(120,seconds=1200);aa,bb,out['gauge_shift']=spatial(120,p=replace(Parameters(),href=8e5),seconds=1200)
 out['gauge_diff']=[float(np.max(abs(a[:,[0,1,2,3,5,6]]-aa[:,[0,1,2,3,5,6]]))),float(np.max(abs(quantities(a,Parameters())[2]-quantities(aa,replace(Parameters(),href=8e5))[2]))),float(np.max(abs(temperatures(b,Parameters(),4e4,2e5)[0]-temperatures(bb,replace(Parameters(),href=8e5),4e4,2e5)[0])))]
 assert max(out['gauge_diff'])<1e-8
 a,b,out['local_only']=spatial(120,p=Parameters(rotation=0),seconds=7200,transport=False,opening_wind=0)
 aa,bb,out['matched_moving']=spatial(120,p=Parameters(rotation=0),seconds=7200,opening_wind=0)
 out['matched_horizontal_delta']=[float(np.max(abs(a[:,5]-aa[:,5]))),float(np.max(abs(b[:,0]-bb[:,0]))),float(np.max(abs(quantities(a,Parameters(rotation=0))[2]-quantities(aa,Parameters(rotation=0))[2])))]
 a,b,out['high_pressure_conditional']=spatial(120,dry_pressure=11606.2,seconds=1200)
 (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
