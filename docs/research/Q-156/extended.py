"""Q156 actual Q150 Q145 sphere with Q155 finite-Re drag and independent Q144 mathematical optic domain."""
from pathlib import Path
import sys,contextlib,importlib.util,inspect,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-150'));import coupled as K
C=K.C;Q=K.Q;O=K.O;p=K.p
spec=importlib.util.spec_from_file_location('q156_q155',D/'Q-155/model.py');D155=importlib.util.module_from_spec(spec);sys.modules[spec.name]=D155;spec.loader.exec_module(D155)
legacy=C.q107.drag;oldflux=O.column_flux
# Only old drag-specific 35um guard in optical column is changed. Q144
# direct Mie independently supports <=100um, temperature/wavelength guards
# retained. Actual Q155 dimensionless guard is applied to every radiative
# opening and each original Q145 particle handoff, never merely remove cap.
s=inspect.getsource(oldflux);old="if r[j]>35:raise ValueError('Q107 coupled radius guard >35um; standalone Mie still possible')";assert s.count(old)==1;s=s.replace(old,"if r[j]>100:raise ValueError('Q156 independent Q144 optical radius >100um; no extrapolation')");ns=dict(oldflux.__globals__);exec(compile(s,'<Q156 Q144 mathematical domain separate from actual Q155 drag>','exec'),ns);newflux=ns['column_flux']

def check_radii(q,N,z,broadband):
 diag=K.K.radii(q,N,z)
 if broadband:
  ice=diag['ice']>0;rr=diag['radius'];T=diag['T']
  bad=ice&((rr<.8e-6)|(rr>100e-6)|(T<160)|(T>270))
  if np.any(bad):
   i,j=np.argwhere(bad)[0];raise ValueError(f'Q156 Q144 independent optical guard cell={i} layer={j} r={rr[i,j]:.12g} T={T[i,j]:.12g}; no extrapolation')
 return diag

def heat(q,s,N,z,m,record,omega,enabled,p0=p):
 # Validate current post-fall/pre-radiation Q155 domain and standalone Q144
 # optical domain; actual Q150 flux and heat update use the same q/T/N.
 check_radii(q,N,z,True);return K.broadband_heat(q,s,N,z,m,record,omega,enabled,p0)

s=inspect.getsource(K.K.run_step);old='q,s,rad,fr=C.heat(q,s,z,m,record,omega,True,p);';assert s.count(old)==1;s=s.replace(old,'q,s,rad,fr=heat(q,s,N,z,m,record,omega,True,p) if broadband else C.heat(q,s,z,m,record,omega,True,p);');s=s.replace('alpha=1.,fall=True):','alpha=1.,fall=True,broadband=True):');s=s.replace('end=radii(q,N,z)','end=check_radii(q,N,z,broadband)');ns=dict(K.K.run_step.__globals__,heat=heat,check_radii=check_radii);exec(compile(s,'<Q156 actual Q145 with Q150 heat and Q155 drag>','exec'),ns);base=ns['run_step']

@contextlib.contextmanager
def scoped(mode):
 assert C.q107.drag is legacy and O.column_flux is oldflux
 try:
  C.q107.drag=D155.drag if mode=='loth' else legacy
  O.column_flux=newflux if mode=='loth' else oldflux
  yield
 finally:C.q107.drag=legacy;O.column_flux=oldflux

def run_step(q,s,N,Ng,z,m,record,omega,*,alpha=1.,broadband=True,mode='loth'):
 if mode not in ('loth','legacy'):raise ValueError('explicit Q156 drag law')
 with scoped(mode):return base(q,s,N,Ng,z,m,record,omega,alpha=alpha,fall=True,broadband=broadband)
