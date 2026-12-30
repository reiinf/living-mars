"""Actual finite two-layer edge run and independent pressure/energy checks."""
import model as m
from dataclasses import replace
from pathlib import Path
import numpy as np,json,hashlib
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def desc(p):return {k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in p.items()}
def main():
 a=m.pair();b=m.pair(3,'heldout')
 cases={}
 for name,p,Tup,eps,layer,dt,seconds,work in [
  ('ridge_isothermal_rest',a,265.6747507,0.,0,300,88775,True),
  ('ridge_stratified_rest',a,280.,0.,0,300,88775,True),
  ('heldout_stratified_rest',b,280.,0.,0,300,88775,True),
  ('ridge_lower_pulse600',a,280.,.006,0,600,7200,True),
  ('ridge_lower_pulse300',a,280.,.006,0,300,7200,True),
  ('ridge_lower_pulse150',a,280.,.006,0,150,7200,True),
  ('ridge_upper_pulse',a,280.,.004,1,150,3600,True),
  ('heldout_lower_pulse',b,280.,.003,0,150,3600,True),
  ('ridge_work_disabled',a,280.,.006,0,150,7200,False)]:
  s,T,u=m.initial(p,Tup=Tup,pulse=eps,layer=layer);r=m.run(p,s,T,u,seconds,dt,interface_work=work);r.update(pair=desc(p),pulse=eps,layer=layer);cases[name]=r;print(name,r['maxwind'],r['mass_res'],r['energy_res'],flush=True)
  assert r['mass_res']<1e-12 and r['energy_res']<1e-12 and r['layer_energy_res']<1e-12 and r['max_work_error']<1e-5
  if eps==0:assert r['maxwind']<1e-8
  else:assert r['maxwind']>1e-3
 # Independent Q62 local hydrostat geometry and direct log-pressure path
 # quadrature for both initial and final actual states of all default tests.
 qerr=[];force_err=[];max_conjugate=0.;nx,w=np.polynomial.legendre.leggauss(16);t=(nx+1)/2;w=w/2
 p62=replace(m.q62.P,R=m.R)
 for c in cases.values():
  p={k:np.asarray(v) if k in ('area','z','xyz','dry_ref') else v for k,v in c['pair'].items()}
  for rec in (c['initial'],c['final']):
   s,T,u=(np.array(rec[k]) for k in ('s','T','u'));g=m.geom(s,T,u,p['z'])
   for j in range(2):
    q=np.zeros((2,8));q[:,0]=s[j];q[:,4]=m.CP*s[j]*T[j]
    oracle=m.q62.geometry(q,p62)
    qerr.append([abs(oracle['z_interface']-g['zi_rel'][j]),max(abs(oracle['E']+m.G*s[j]*p['z'][j]+g['K'][j]-g['E'][j]))])
   # Numerically integrate p slope along exponential (log-pressure linear)
   # path; independent of logmean closed-form implementation.
   pb=np.exp((1-t)*np.log(g['Pb'][0])+t*np.log(g['Pb'][1]));pi=np.exp((1-t)*np.log(g['Pi'][0])+t*np.log(g['Pi'][1]))
   db=p['z'][1]-p['z'][0];di=g['zi'][1]-g['zi'][0]
   exact=g['PiInt'][1]-g['PiInt'][0]+np.array([(w@pb)*db-(w@pi)*di,(w@pi)*di])
   f,terms=m.force(s,T,u,p['z']);force_err.append(float(max(abs(f-exact))))
   max_conjugate=max(max_conjugate,float(abs(sum(terms['interface']))))
 # Independent actual finite-step oracle ledger, direct midpoint work from
 # pressure and interface change and actual exported shared FE/F.
 s,T,u=m.initial(b,pulse=.004,layer=1);sn,tn,un,l=m.step(s,T,u,b,123.)
 old=m.geom(s,T,u,b['z']);new=m.geom(sn,tn,un,b['z']);W=.5*(old['Pi']+new['Pi'])*(new['zi']-old['zi'])
 Ae=b['area'];sig=np.array([-1.,1.])[:,None]
 expected=old['E']+sig*123*l['FE']/Ae[:,None]+np.column_stack((-W,W))
 oracle_step=dict(energy_error=float(max(abs(new['E']-expected).ravel())),work_error=float(max(abs(W-l['work']))),upper_pressure_delta=(new['Pi']-old['Pi']).tolist(),interface_delta=(new['zi']-old['zi']).tolist())
 # Datum shift is purely fixed terrain height offset: adjust stored E through
 # geom; matched initial mass,T,u, no actual terrain change.
 g=dict(a);g['z']=a['z']+1e5;s,T,u=m.initial(a,pulse=.006);r1=m.run(a,s,T,u,1800,150);r2=m.run(g,s,T,u,1800,150)
 gauge={k:float(max(abs(np.asarray(r1['final'][k])-r2['final'][k]).ravel())) for k in ('s','T','u','Pi')}
 assert max(np.asarray(qerr)[:,0])<1e-8 and max(np.asarray(qerr)[:,1])<1e-5 and max(force_err)<1e-5 and max_conjugate==0
 assert oracle_step['energy_error']<1e-5 and oracle_step['work_error']<1e-6 and max(gauge.values())<1e-8
 def change(a,b):return {k:float(max(abs(np.asarray(cases[a]['final'][k])-cases[b]['final'][k]).ravel())) for k in ('s','T','u','zi','Pi')}
 res=dict(cases=cases,refine600_300=change('ridge_lower_pulse600','ridge_lower_pulse300'),refine300_150=change('ridge_lower_pulse300','ridge_lower_pulse150'),invalid_no_work_difference=change('ridge_lower_pulse150','ridge_work_disabled'),q62_geometry_max=np.max(qerr,axis=0).tolist(),pressure_path_max_error=max(force_err),interface_force_pair_error=max_conjugate,oracle_step=oracle_step,gauge=gauge,constants=dict(R=m.R,cp=m.CP,g=m.G),source_sha={str(f.relative_to(m.ROOT)):sha(f) for f in (m.ROOT/'Q-59/terrain-320.npz',m.ROOT/'Q-59/terrain-1280.npz',m.ROOT/'Q-59/snapshot.json',m.ROOT/'Q-62/column.py',m.ROOT/'Q-37/core/thermo.py',Path(m.__file__),Path(__file__))})
 Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
