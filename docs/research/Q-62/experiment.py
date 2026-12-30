"""Reproduce hydrostatic energy identity, pulse and closed budgets."""
import column as c
from dataclasses import replace
from scipy.integrate import quad
from pathlib import Path
import numpy as np,json,hashlib
P=c.P;dest=Path(__file__).with_name('results.json')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def audit_geom(q,p=P):
 a=c.geometry(q,p);z=[0.,a['z_interface']]
 # Independent pressure integration in normalized layer mass coordinate
 # x=(Pb−p)/(Pb−Pt). Top x=1 logarithmic singularity is integrable.
 G=[]
 for j in range(2):
  Pb,Pt=a['Pb'][j],a['Pt'][j];sigma=(Pb-Pt)/p.g
  fun=lambda x:z[j]+a['scale'][j]*np.log(Pb/(Pb-(Pb-Pt)*x))
  G.append(p.g*sigma*quad(fun,0.,1.,epsabs=1e-8,epsrel=1e-11)[0])
 return float(max(abs(np.array(G)-a['G'])))
def main():
 q,s,z=c.q55.init();dry,ds,dz=c.q55.init(dry=True);no=dict(mix=0.,fall=0.,k=0.,settle=0.,cooling=0.,sensible=0.,conductance=0.)
 cases=[('dt600',q,s,600,{}),('dt300',q,s,300,{}),('dt150',q,s,150,{}),('no_fall',q,s,300,dict(fall=0.)),('no_cooling',q,s,300,dict(cooling=0.)),('no_ground_mass_exchange',q,s,300,dict(k=0.,settle=0.)),('wet_closed',q,s,300,no),('dry_closed',dry,ds,300,no)]
 r={}
 for name,a,b,dt,cfg in cases:
  r[name]=c.run(a,b,P,dt=dt,**cfg)
  print(name,r[name]['final']['T'],r[name]['final']['I'],r[name]['transfer']['ice_fall'],flush=True)
  dest.write_text(json.dumps(dict(preliminary=r),indent=2)+'\n')
 fixed=c.q55.run(q,s,z,P,dt=300)
 # Reconstruct the actual archived Q55 final H from independent phase
 # masses and temperature, then evaluate its physical hydrostatic U+G book.
 ff=fixed['final'];D,W,V,L,I,T=[np.array(ff[k]) for k in ('dry','W','V','L','I','T')]
 H=np.array([c.ground.ent(t,d,v,l,i,P) for t,d,v,l,i in zip(T,D,V,L,I)])
 fq=np.column_stack((D+W,np.zeros((2,3)),H,W,V,L))
 fs=c.ground.surface_state(ff['surfaceW'],ff['surfaceT'],ff['deepT'],c.q55.M,P,c.CS,c.CD,liquid_fraction=ff['surfaceL']/ff['surfaceW'])
 physical0=c.inventory(q,s,P);physical1=c.inventory(fq,fs,P)
 fixed_physical=dict(initial=physical0.tolist(),final=physical1.tolist(),energy_residual=float(physical1[2]-physical0[2]+fixed['controls']['cooling']*fixed['seconds']),old_book_initial=fixed['initial_budget'])
 assert abs(fixed_physical['energy_residual']-fixed['transfer']['fall_gpe'])<1e-4
 guards=0
 for bad in (q[:1],q*np.nan,np.array([[-1.,0,0,0,1,0,0,0],q[1]]),np.array([[1.,0,0,0,1,2,0,0],q[1]])):
  try:c.geometry(bad,P)
  except ValueError:guards+=1
  else:raise AssertionError('invalid geometry accepted')
 # Actual 50-kg/m² parcel raises upper weight by 185.5 Pa and shifts interface.
 pulse,led=c.pulse(q,P,50.);a,b=c.geometry(q,P),c.geometry(pulse,P)
 pulse_audit=dict(before=c.metrics(q,s,P),after=c.metrics(pulse,s,P),ledger=led,
  delta_pressure=float(b['Pb'][1]-a['Pb'][1]),delta_height=b['z_interface']-a['z_interface'],
  budget_delta=(c.inventory(pulse,s,P)-c.inventory(q,s,P)).tolist(),
  independent_g_error=max(audit_geom(q),audit_geom(pulse)))
 assert abs(pulse_audit['delta_pressure']-50*P.g)<1e-9 and max(abs(np.asarray(pulse_audit['budget_delta'])))<1e-6
 # Genuine heating at fixed mass: pressure unchanged, lower expands,
 # upper physical energy increases by interface pressure work although H fixed.
 heat=q.copy();heat[0,4]+=5e6;heat,_=c.q55.project(heat,P);h=c.geometry(heat,P);hl=c.account(q,heat,P)
 heat_audit=dict(ledger=hl,delta_pressure=(h['Pb']-a['Pb']).tolist(),delta_height=h['z_interface']-a['z_interface'],budget_delta=(c.inventory(heat,s,P)-c.inventory(q,s,P)).tolist(),independent_g_error=audit_geom(heat))
 assert max(abs(np.asarray(heat_audit['delta_pressure'])))==0 and hl['work']>0 and abs(hl['delta_h'][1])<1e-6 and abs(heat_audit['budget_delta'][2]-5e6)<1e-6
 # Gauge invariance full run (actual phase/source/geometry).
 pg=replace(P,href=8e5);qg=q.copy();sg=s.copy();qg[:,4]+=qg[:,5]*pg.href;sg[:,1]+=sg[:,0]*pg.href
 g=c.run(qg,sg,pg,seconds=1800,dt=300);ref=c.run(q,s,P,seconds=1800,dt=300)
 gauge={k:float(max(abs(np.asarray(g['final'][k])-ref['final'][k]))) for k in ('T','W','z_mean','G')}
 for name,a in r.items():
  assert max(a['max_residual'][:2])<1e-8 and a['max_residual'][2]<1e-4 and a['interface_residual']<1e-6,name
 assert r['dt150']['transfer']['ice_fall']>0 and r['dt150']['final']['I'][1]>0 and r['no_cooling']['transfer']['ice_fall']==0
 assert r['wet_closed']['max_residual']==[0.,0.,0.] and r['dry_closed']['max_residual']==[0.,0.,0.]
 def diff(a,b):
  a,b=r[a]['final'],r[b]['final'];return {k:float(np.max(abs(np.asarray(a[k])-np.asarray(b[k])))) for k in ('T','W','I','Pbase','z_interface','z_mean','surfaceT','surfaceW')}
 result=dict(cases=r,fixed_q55_same_H=fixed,fixed_q55_physical=fixed_physical,invalid_geometry_rejected=guards,pulse=pulse_audit,heat=heat_audit,gauge=gauge,refine600_300=diff('dt600','dt300'),refine300_150=diff('dt300','dt150'),source_sha={str(p.relative_to(c.ROOT)):sha(p) for p in (c.ROOT/'Q-49/sphere/thermo.py',c.ROOT/'Q-45/warm-column/model.py',c.ROOT/'Q-55/column.py',Path(c.__file__),Path(__file__))})
 dest.write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
