"""Finite common-bank moving cohort phase, Q185 radius event expressed stably in log(radius^3/core^3).
Only descending subflow changed; original Q168 BE growth retained. Macro activation once.
"""
import numpy as np,math
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import provider as V
K=V.K;M=K.M;R0=K.R0;CO=K.CO
def descending(old,other,ne,H,d,W,Pa,dt,alpha,rtol=2e-8,atol=2e-11,solver='LSODA'):
 """Same Q137 actual flux, common finite W/H; normalized logarithmic mantle transform.
 Exact bare-core terminal root only, no positive trace cutoff. Numerical equilibrium crossing
 is separately stopped at nonzero bounded state, never counted as bare-core release.
 """
 base=CO*ne*R0**3
 if not base>0 or not old>0:raise ArithmeticError('positive finite radius event stock')
 x=math.log1p(old/base);we=W-other
 if not 0<old<=we or not x>0:raise ArithmeticError('finite shared vapor event')
 def amount(y):
  y=float(y)
  if y>=1:return old
  if y<=0:return 0.
  return min(old,base*math.expm1(x*y))
 def fr(y):
  i=amount(y);return M.flux(M.temp(H,d,W,other+i),Pa,d,we,i,ne,R0,alpha)
 f0=fr(0.);f1=fr(1.)
 if f1>=0:return old,-1.,0,False
 # If a sign root is bracketed, preserve its positive mantle; numerical explicit
 # RK crossing cannot manufacture a bare nucleus. Q185 physically monotone
 # scalar flow under frozen others approaches equilibrium asymptotically.
 lower=0.
 if f0>=0:lower=brentq(fr,0.,1.,xtol=1e-14)
 def rhs(t,y):
  yy=max(lower,min(1.,float(y[0])));i=amount(yy);net=fr(yy)
  # Only numerical stage outside root is clipped; accepted y bounded below.
  if yy<=lower and lower>0:return [0.]
  return [min(0.,net)/(x*(base+i))]
 def depleted(t,y):return float(y[0])-lower
 depleted.terminal=True;depleted.direction=-1
 sol=solve_ivp(rhs,(0.,dt),[1.],events=depleted,rtol=rtol,atol=atol,method=solver)
 if not sol.success:raise ArithmeticError('finite event radius integration convergence')
 if len(sol.t_events[0]):
  y=lower;root=float(sol.t_events[0][0]);event=root if lower==0 and f0<0 else -1.;eqStop=lower>0
 else:
  y=float(sol.y[0,-1]);event=-1.;eqStop=False
  if y<lower-1e-10 or y>1+1e-10:raise ArithmeticError('accepted event radius outside finite root interval')
  y=max(lower,min(1.,y))
 new=amount(y)
 if event<0 and new==0:raise ArithmeticError('zero mantle without actual descending event')
 if not 0<=new<=old or new>we:raise ArithmeticError('finite event bank exceeded')
 return new,event,int(sol.nfev),eqStop

def phase(q,I,N,U,z,dt,alpha,wgt,reverse=False,subdt=50.,method='event',rtol=2e-8,atol=2e-11,solver='LSODA'):
 q=q.copy();I=I.copy();N=N.copy();U=U.copy();I0=I.copy();_,g=K.K138.geom(q,z,K.p);P=np.column_stack((g['Pb'],g['Pi']));bins=len(wgt);release=np.zeros_like(I);born=np.zeros_like(N);events=np.full_like(I,-1.);evals=np.zeros_like(I);sublim=np.zeros_like(I);grow=np.zeros_like(I);eqstop=np.zeros_like(I)
 # Atmospheric base pressure/dry mass/total water/enthalpy/momentum remain
 # frozen throughout the phase-only operator. Both origins share W and H.
 for c,l in np.argwhere((q[:,:,5]>0)|(N.sum(axis=2)>0)):
  row=q[c,l];Pa=float(P[c,l]);W=float(row[5]);d=float(row[0]-W);H=float(row[4]-.5*np.dot(row[1:4],row[1:4])/row[0]);total=float(I[c,l].sum());T=float(g['T'][c,l]);act=N[c,l].sum();S=M.pv(Pa,d,W-total)/M.psat(T) if T<=273.16 else 0.;crit=M.critical(T,'AIDA')
  if T>273.16:
   if total>0 or act>0:raise ValueError('Q186 ice-only phase domain')
   continue
  # Only the original once-per-macro phase activation rule. No extra
  # activation opportunity merely because a numerical subcycle was added.
  if act==0 and crit is not None and S>=crit and S>M.pressure_eq(T,R0)/M.psat(T):
   for orig in range(2):
    n=U[c,l,orig,0];sl=slice(orig*bins,(orig+1)*bins);N[c,l,sl]=n*wgt;born[c,l,sl]=n*wgt;U[c,l,orig,0]=0.
  elapsed=0.;cycle=0
  while elapsed<dt-1e-10:
   ds=min(subdt,dt-elapsed);ids=np.flatnonzero(N[c,l]>0);ids=ids[::-1] if bool(reverse)^bool(cycle%2) else ids
   if not len(ids):break
   # Same flat-equilibrium upper bound on the original BE growth branch.
   row[6]=W-I[c,l].sum();eq,_=M.q108.project_layer(row[None],np.array([Pa/K.p.g]));eqI=W-eq[0,6]
   for k in ids:
    old=float(I[c,l,k]);other=float(I[c,l].sum()-old);ne=float(N[c,l,k]);we=W-other
    if we<old:raise ArithmeticError('Q186 shared vapor exhausted')
    def rhs(x):return M.flux(M.temp(H,d,W,other+x),Pa,d,we,x,ne,R0,alpha)
    f=rhs(old);F=lambda x:x-old-ds*rhs(x);event=-1.;new=old
    if f>0 and old<we:
     b=max(old,min(we,eqI-other));new=brentq(F,old,b,xtol=1e-16) if b-old>1e-16 else old
    elif f<0 and old>0:
     if method=='event':
      new,event,nf,es=descending(old,other,ne,H,d,W,Pa,ds,alpha,rtol,atol,solver);evals[c,l,k]+=nf;eqstop[c,l,k]+=int(es)
     elif method=='implicit':
      new=0. if F(0)>=0 else brentq(F,0.,old,xtol=1e-16)
      if new==0:event=ds
     else:raise ValueError('phase mode')
    elif f<0 and old==0:event=0. # bare activated nucleus returning to eligible origin
    if not 0<=new<=we:raise ArithmeticError('Q186 shared equilibrium root outside stock')
    if event>=0:
     assert new==0;release[c,l,k]+=ne;U[c,l,k//bins,0]+=ne;N[c,l,k]=0.;events[c,l,k]=elapsed+event
    I[c,l,k]=new;sublim[c,l,k]+=max(0.,old-new);grow[c,l,k]+=max(0.,new-old)
   row[6]=W-I[c,l].sum();elapsed+=ds;cycle+=1
 # Q168 exact q8 representation still checked by actual solver after this.
 return q,I,N,U,I-I0,release,born,dict(phaseEventTime=events,phaseEventEval=evals,phaseSublimGross=sublim,phaseGrowGross=grow,phaseEqStop=eqstop)
