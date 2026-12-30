"""Adversarial actual production limiter via intentionally injected face-energy
flux; not generated MUSCL physics, explicitly tests local fallback path."""
from test import *
p=Parameters(Tmin=155,Tmax=310);m=Mesh(1);q=state(170.,309.9,0.,0.,0.,m,p)
original=Reconstruction.correction;edge=0
for magnitude in (1e18,1e22):
 def inject(self,x,pp,active=True):
  d,k,c=original(self,x,pp,active);d[edge,1]+=magnitude
  return d,k,c
 Reconstruction.correction=inject
 calls=[]
 def audit(**r):calls.append(dict(alpha_edge=float(r['alpha'][edge]),alpha_zero=int(np.count_nonzero(r['alpha']==0)),alpha_lt1=int(np.count_nonzero(r['alpha']<1-1e-12)),correction_stats=r['correction_stats']))
 r,l=run(q,m,p,1.,dtmax=1.,on_flux=audit)
 assert l['bracket_shrinks']>0 and l['energy_relative_residual']<1e-12
 assert calls[0]['alpha_lt1']<len(m.l)
 record(dict(test='injected_energy_face_guard',magnitude=magnitude,ledger=l,callback=calls,final=diagnostic(r,m,p)))
 Reconstruction.correction=original
