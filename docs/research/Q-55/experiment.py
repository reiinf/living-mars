"""Reproducible controls and independent budget/weight checks."""
import column as c
from pathlib import Path
from dataclasses import replace
import hashlib,json,numpy as np
Q=c.P
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 q,s,z=c.init();a,b=c.collapse(q,z,Q)
 assert max(abs(c.inventory(q,s,z,Q)-c.inventory(a,s,b,Q)))<3e-7
 cent=q.sum(axis=0,keepdims=True);zc=np.array([sum(q[:,0]*z)/sum(q[:,0])]);cent,_=c.project(cent,Q)
 assert max(abs(c.inventory(q,s,z,Q)-c.inventory(cent,s,zc,Q)))<3e-7
 dry,ds,dz=c.init(dry=True)
 no=dict(mix=0.,fall=0.,k=0.,settle=0.,cooling=0.,sensible=0.,conductance=0.)
 cases=[('two_dt600',q,s,z,600,{}),('two_dt300',q,s,z,300,{}),('two_dt150',q,s,z,150,{}),
 ('one_matched',a,s,b,300,{}),('one_centroid_matched',cent,s,zc,300,{}),
 ('no_vertical_swap',q,s,z,300,dict(mix=0.)),('no_fall',q,s,z,300,dict(fall=0.)),
 ('no_ground_mass_exchange',q,s,z,300,dict(k=0.,settle=0.)),('no_cooling',q,s,z,300,dict(cooling=0.)),
 ('dry_closed',dry,ds,dz,300,no),('wet_closed',q,s,z,300,no)]
 results={};dest=Path(__file__).with_name('results.json')
 for name,p,g,h,dt,cfg in cases:
  p,_=c.project(p,Q)
  results[name]=c.run(p,g,h,Q,dt=dt,**cfg)
  print(name,results[name]['final']['T'],results[name]['final']['I'],results[name]['transfer']['ice_fall'],flush=True)
  dest.write_text(json.dumps(dict(preliminary=results),indent=2)+'\n')
 # Independent checks direct formula for upper ice-only donor transfer, with
 # cold upper init forced saturated by finite increase of water stock, not Q55 run.
 r=q.copy();r[1,0]+=3.;r[1,5]+=3.;r[1,6]+=3.;r[1,4]+=3*c.th.phase_enthalpy(245.,'vapour',Q)
 r,T=c.project(r,Q);I=r[1,5]-r[1,6]-r[1,7];assert I>0
 dt=300.;fall=1e-4;f=I*(1-np.exp(-fall*dt));h=f*c.th.phase_enthalpy(T[1],'ice',Q)
 y,fl=c.vertical(r,z,Q,dt,0.,fall)
 exp=np.array([r[0,4]+h+f*Q.g*z[1],r[1,4]-h])
 audit=dict(upper_stock=I,fall=f,fall_gpe=f*Q.g*z[1],mass_residual=float(max(abs((y[:,0]-r[:,0])-np.array([f,-f])))),enthalpy_residual=float(max(abs(y[:,4]-exp))),pressure_weight_residual=0.)
 for v in results.values():
  for rec in [v['initial'],v['final'],*v['history']]:
   w=np.array(rec['W'])+np.array(rec['dry']);err=max(abs(np.array(rec['Pbase'])-Q.g*np.cumsum(w[::-1])[::-1]));audit['pressure_weight_residual']=max(audit['pressure_weight_residual'],float(err))
 assert audit['mass_residual']<1e-11 and audit['enthalpy_residual']<1e-6 and audit['pressure_weight_residual']<1e-10
 assert results['two_dt150']['initial']['I']==[0.,0.] and results['two_dt150']['max_upper_ice']>0 and results['two_dt150']['transfer']['ice_fall']>0
 for name,r in results.items():
  assert r['max_residual'][0]<1e-8 and r['max_residual'][1]<1e-10 and r['max_residual'][2]<1e-4,name
 for c0 in ('dry_closed','wet_closed'):
  assert max(abs(np.array(results[c0]['initial']['T'])-results[c0]['final']['T']))<1e-10
 # Gauge invariance of complete operator using same initial thermal state and water stock
 pg=replace(Q,href=8e5);qg=q.copy();sg=s.copy();qg[:,4]+=qg[:,5]*pg.href;sg[:,1]+=sg[:,0]*pg.href
 g=c.run(qg,sg,z,pg,seconds=1800,dt=300);ref=c.run(q,s,z,Q,seconds=1800,dt=300)
 audit['gauge_temperature_max']=float(max(abs(np.array(g['final']['T'])-ref['final']['T'])))
 audit['gauge_water_max']=float(max(abs(np.array(g['final']['W'])-ref['final']['W'])))
 assert audit['gauge_temperature_max']<1e-8 and audit['gauge_water_max']<1e-8
 def change(x,y):
  a,b=results[x]['final'],results[y]['final']
  return {k:float(np.max(abs(np.asarray(a[k])-np.asarray(b[k])))) for k in ('T','W','I','Pbase','surfaceT','surfaceW')}
 result=dict(cases=results,refine600_300=change('two_dt600','two_dt300'),refine300_150=change('two_dt300','two_dt150'),audit=audit,source_sha={str(p.relative_to(c.ROOT)):sha(p) for p in (c.ROOT/'Q-49/sphere/thermo.py',c.ROOT/'Q-45/warm-column/model.py',Path(c.__file__),Path(__file__))})
 dest.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
