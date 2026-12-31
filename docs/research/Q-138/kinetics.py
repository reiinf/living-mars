"""Q138 frozen atmospheric species bridge; actual Q114/Q126 operators, Q137 only phase source.
No mutation of imported source files. Finite counted nuclei as conditional passive first-order tracer.
"""
from pathlib import Path
import sys,importlib.util,contextlib,inspect,json,numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-114'));import model as C
sys.path.insert(0,str(D/'Q-132'));import batch
Q=C.q108;p=C.p;th=Q.th;G=Q.G
assert batch.coupled is C
spec=importlib.util.spec_from_file_location('q138q137',D/'Q-137/model.py');M=importlib.util.module_from_spec(spec);sys.modules[spec.name]=M;spec.loader.exec_module(M)
base_geometry=Q.geometry;base_step=Q.step;base_eq=th.equilibrium;base_phase=C.ground.phase;base_lower=Q.solve_lower

def frozen(q,p0):
 s,u,w,v,d,i,l=th.masses(q);H=q[:,4]-.5*s*np.sum(u*u,axis=1)
 if np.any(l>0):raise ValueError('Q138 liquid air unsupported')
 # Exact affine all-vapour; true caloric branch for ice only, no equilibrium.
 T=(H-w*(p0.vapour_offset+p0.href))/(p0.cp*d+p0.cpv*w)
 a=i>0
 if np.any(a):
  tt=T[a]+i[a]*M.latent(210)/(p0.cp*d[a]+p0.cpv*w[a]);hh=H[a]
  for _ in range(7):
   # Use actual Q45 caloric equations, never evaluate ice outside supported T.
   if np.any((tt<p0.Tmin)|(tt>th.TM)):raise ValueError('Q138 frozen ice caloric domain')
   diff=th.hmix(tt,d[a],v[a],i[a],l[a],p0)-hh;tt-=diff/th.cmix(tt,d[a],v[a],i[a],l[a],p0)
  if np.max(abs(th.hmix(tt,d[a],v[a],i[a],l[a],p0)-hh))>1e-6:raise ArithmeticError('Q138 frozen invert residual')
  T[a]=tt
 if np.any((T<p0.Tmin)|(T>p0.Tmax)):raise ValueError('Q138 frozen temperature domain')
 return q.copy(),T

def lower(row,over,Hfixed,c,hfac,h0,p0):
 s,u,w,v,d,i,l=th.masses(row);K=.5*s*np.sum(u*u,axis=1);R=p0.R*d+p0.Rv*v
 if np.any(l>0) or np.any(abs(c)*hfac>1.5):raise ValueError('Q138 frozen horizontal pressure domain')
 # H(T)-c*hfac*R*T=Hfixed. Affine exact for all vapour; actual
 # Q45 frozen ice caloric EOS with safeguarded scalar bracketing otherwise.
 den=p0.cp*d+p0.cpv*w-c*hfac*R
 if np.any(den<=0):raise ValueError('Q138 frozen pressure contraction')
 T=(Hfixed-w*(p0.vapour_offset+p0.href))/den;ni=np.ones(len(row),int)
 for j in np.flatnonzero(i>0):
  def fun(t):return float(th.hmix(np.array([t]),d[j:j+1],v[j:j+1],i[j:j+1],l[j:j+1],p0)[0]-c[j]*hfac[j]*R[j]*t-Hfixed[j])
  T[j]=brentq(fun,p0.Tmin,th.TM,xtol=1e-11);ni[j]=2
 if np.any((T<p0.Tmin)|(T>p0.Tmax)):raise ValueError('Q138 frozen horizontal temperature domain')
 h=hfac*R*T;out=row.copy();out[:,4]=Hfixed+c*h+K
 return out,T,h,ni

# Replace only the phase inversion and equilibrium-only saturation assertion.
# Retain finite donor, work, terrain torque, pressure, optical, ground guards.
s=inspect.getsource(base_geometry);old="Q=q.copy();Q[:,0],Tl=project_layer(q[:,0],q[:,:,0].sum(axis=1),p0);Q[:,1],Tu=th.equilibrium(q[:,1],p0);T=np.column_stack((Tl,Tu))";assert s.count(old)==1;s=s.replace(old,"Q=q.copy();Q[:,0],Tl=frozen(q[:,0],p0);Q[:,1],Tu=frozen(q[:,1],p0);T=np.column_stack((Tl,Tu))")
ns=dict(base_geometry.__globals__,frozen=frozen);exec(compile(s,'<Q138 frozen geometry>','exec'),ns);geom=ns['geometry']
s=inspect.getsource(base_step);old="if supersat>1e-7 or cloudErr>1e-8:raise ArithmeticError('phase saturation guard')";assert s.count(old)==1;s=s.replace(old,"if np.max(abs(constituent(nxt)-rawconst))>1e-12:raise ArithmeticError('Q138 forbidden horizontal phase change')")
ns=dict(base_step.__globals__,geometry=geom,solve_lower=lower);exec(compile(s,'<Q138 frozen horizontal actual Q108>','exec'),ns);hstep=ns['step']
@contextlib.contextmanager
def scoped():
 assert Q.geometry is base_geometry and Q.step is base_step and th.equilibrium is base_eq and C.ground.phase is base_phase
 try:
  # q126 batch scope without Q124: exact equilibrium-specific optimisations
  # are not applicable to modified prognostic phase semantics.
  Q.geometry=geom;Q.step=hstep;th.equilibrium=frozen;C.ground.phase=frozen
  with batch.scoped(p,clouds=True,fast=False,batched=True):yield
 finally:Q.geometry=base_geometry;Q.step=base_step;th.equilibrium=base_eq;C.ground.phase=base_phase

def init_n(q,z,n):
 _,g=geom(q,z,p);Pb=np.column_stack((g['Pb'],g['Pi']));vol=g['PiInt']/Pb
 N0=n*1e6*vol
 # Fixed finite 1% eligible population; remaining 99% not eligible within
 # conditional AIDA envelope. Recycling mantle returns eligible dust.
 return np.stack((.01*N0,.99*N0,np.zeros_like(N0)),axis=-1),np.zeros(len(q))

def nuclei_transport(N,Ng,q0,led,m,dt):
 N=N.copy();Ng=Ng.copy();q=q0.copy();A=m.area
 # Actual shared equal air mass parcels, all three tracer populations.
 f=led['mixMass'];ratio=f[:,None]/q[:,:,0];d=N[:,0]*ratio[:,0,None]-N[:,1]*ratio[:,1,None];N[:,0]-=d;N[:,1]+=d;q+=led['mix_dq']
 # Upper and lower sedimenting active dust ride with actual ice withdrawal.
 I=Q.constituent(q)[:,:,2];ratio=np.divide(led['fallMass'],I[:,1],out=np.zeros(len(q)),where=I[:,1]>0);move=N[:,1,2]*ratio;N[:,1,2]-=move;N[:,0,2]+=move;q+=led['fall_dq'];q+=led['rad_dq']
 I=Q.constituent(q)[:,:,2];ratio=np.divide(led['ice_settled'],I[:,0],out=np.zeros(len(q)),where=I[:,0]>0);move=N[:,0,2]*ratio;N[:,0,2]-=move;Ng+=move;q+=led['ground_dq']
 # Shared upwind face air flux transports remaining tracer, exactly matching
 # Q108 donor and finite step, no independent tracer drift or source.
 F=led['h_F'];don=np.where(F>=0,m.l[:,None],m.r[:,None]);j=np.arange(2)[None,:];fn=F[:,:,None]*N[don,j]/q[don,j,0,None];N+=dt*C.q84.scat(m,-fn,fn)/A[:,None,None]
 if np.any(N<0) or np.any(Ng<0):raise ArithmeticError('negative nuclei bank')
 return N,Ng

def micro(q,z,N,dt,*,alpha=1.,gate='AIDA',r0=.8e-6):
 # Q137 finite activation and actual growth flux, stateful conditional
 # single eligible reservoir rather than calling run() and resetting it.
 q=q.copy();N=N.copy();_,g=geom(q,z,p);P=np.column_stack((g['Pb'],g['Pi']));events=[]
 ice=Q.constituent(q)[:,:,2]
 for c,l in np.argwhere((q[:,:,5]>0)|(N[:,:,2]>0)):
  row=q[c,l];Pa=float(P[c,l]);d,w,i,H,T=M.decode(row,Pa) if g['T'][c,l]<=th.TM else (None,None,None,None,None)
  if T is None:
   if N[c,l,2]>0 or ice[c,l]>0:raise ValueError('Q138 melting mantle outside ice-only')
   continue
  S=M.pv(Pa,d,w-i)/M.psat(T);crit=M.critical(T,gate);oldN=N[c,l,2];oldi=i
  if i>0 and oldN<=0:raise ArithmeticError('Q138 ice without nucleus')
  if i==0 and oldN>0 and S<M.pressure_eq(T,r0)/M.psat(T):N[c,l,0]+=oldN;N[c,l,2]=0.;oldN=0.
  if oldN==0 and N[c,l,0]>0 and crit is not None and S>=crit and S>M.pressure_eq(T,r0)/M.psat(T):N[c,l,2]=N[c,l,0];N[c,l,0]=0.
  active=N[c,l,2]
  if active>0:
   def rhs(x):return M.flux(M.temp(H,d,w,x),Pa,d,w,x,active,r0,alpha)
   f=rhs(i)
   if f>0 and i<w:
    # Separate actual Q137 q108 instance; original stable projection only
    # supplies upper bracket, NEVER changes the moving prognostic state.
    eq,_=M.q108.project_layer(row[None],np.array([Pa/M.p.g]));bound=max(i,w-eq[0,6]);end=brentq(lambda x:x-i-dt*rhs(x),i,bound,xtol=1e-16) if bound-i>1e-16 else i
   elif f<0 and i>0:
    fun=lambda x:x-i-dt*rhs(x);end=0. if fun(0)>=0 else brentq(fun,0.,i,xtol=1e-16)
   else:end=i
   if not 0<=end<=w:raise ArithmeticError('Q138 kinetic stock')
   q[c,l,6]=w-end
   if end==0 and f<0:N[c,l,0]+=active;N[c,l,2]=0.
   if end!=i or active!=oldN:events.append([int(c),int(l),float(T),float(S),float(crit or -1),float(oldi),float(end),float(active),float(M.radius(end,active,r0)),float(f)])
 # Mass/enthalpy/momentum unchanged; moving pressure work explicitly booked.
 out,b=geom(q,z,p);return out,N,np.array(events).reshape(-1,10)

def step(q,s,N,Ng,z,m,record,omega,*,n,alpha=1.,gate='AIDA'):
 ice=Q.constituent(q)[:,:,2];active=N[:,:,2];mask=ice>0
 if np.any(mask& (active<=0)):raise ValueError('Q138 missing active nuclei before coupled step')
 if np.any(mask):
  rr=np.array([M.radius(float(i),float(a),.8e-6) for i,a in zip(ice[mask],active[mask])])
  # Old fixed 4um SW/LW and constant 3um settling cannot be transferred
  # beyond validated cold 1-4um optical comparison domain. Even in-range
  # this would be a fixed optical proxy, not a radius-resolved closure.
  if np.any((rr<1e-6)|(rr>4e-6)):raise ValueError('Q138 actual mantle radius outside Q125/Q131 optical domain, no extrapolated next stage')
 with scoped():
  r,ss,led,di=C.step(q,s,z,m,record,omega)
  NN,GG=nuclei_transport(N,Ng,q,led,m,record[0]);frozen_end=r.copy();r,NN,ev=micro(r,z,NN,record[0],alpha=alpha,gate=gate)
  ml=C.account(frozen_end,r,z,m,omega,p);before=C.book(q,s,z,m,omega)[2];after=C.book(r,ss,z,m,omega)[2]
  d=after-before;d[:,2]-=led['ASR']-led['OLR'];glob=m.area.astype(np.longdouble)@d.astype(np.longdouble);glob[3]-=np.sum(record[0]*led['h_St'],dtype=np.longdouble)
 return r,ss,NN,GG,led,di,ev,ml,frozen_end
