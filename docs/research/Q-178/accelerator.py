"""Finite discrete quadrature upper bounds + previously validated empirical table. 
Optical-only substitute; never remove positive cohort. No approximate interpolation outside cells.
"""
from pathlib import Path
import sys,math,json,importlib.util,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-172'));import table as old
X=old.X;O=X.O;E=old.E
BUDGET=old.BUDGET
def physical(T,r):
 return math.isfinite(T) and math.isfinite(r) and 160<=T<=270 and .8<=r<=250
def wave(x):
 x=np.asarray(x);a=np.maximum(x,.001)
 return 4*(1+6*a**(-2/3)+11/a)*(1+6*a**(-2/3)+13/a)*1.000001
def point_upper(x):
 x=np.asarray(x)
 F=1+3/(2+old.nmin**2-old.kmax**2)
 return np.where(x<.001,(4*x*F+8/3*x**4*F*F)*1.000001,wave(x))
# Frozen actual Q144 native quadrature; no RI redistribution or evaluations.
BL=X.fixed();lengths=np.array([len(w) for w,wt,nu in BL]);edges=np.r_[0,np.cumsum(lengths)];lam=np.concatenate([b[0]for b in BL]);nu=BL[-1][2]
wt0=np.concatenate([b[1]for b in BL]);wt0.setflags(write=False);inv=2*np.pi/lam
def ext_bound(T,r):
 if not physical(T,r):raise ValueError('unsupported T/r')
 if r>100:
  # Q167 extended thermal grid differs; use global finite bound.
  return np.full(37,old.UPPER)
 v=point_upper(r*inv);wt=wt0.copy();wt[edges[-2]:]*=O.planck_nu(nu,T)
 avg=np.add.reduceat(v*wt,edges[:-1])/np.add.reduceat(wt,edges[:-1])
 solar=float(wave(2*math.pi*r/5))
 return np.r_[solar,avg]
REP=np.tile((1.,0.,0.),(37,1));REP.setflags(write=False)
class Policy:
 def __init__(self):self.table=old.Table()
 def lookup(self,T,r,area,remaining,mode='hybrid'):
  if not physical(T,r)or not math.isfinite(area)or area<0 or not math.isfinite(remaining)or remaining<0:raise ValueError('finite optical domain/budget')
  # Large r >150 exact even for a trace: Q172 validated scope unchanged.
  if r>150:return None,'large-exact',0.
  cell=self.table.locate(T,r)
  M=REP
  if cell is not None:
   c,u,v=cell;M=old.interp(self.table.M[c['nodes']],u,v)
   if not old.passive(M):raise ArithmeticError('table surrogate not passive')
  # Difference bounded by exact upper + surrogate absolute moment.
  # Fast global test eliminates all expensive quadrature-bound calculations
  # for small-enough area; outside empirical support use finite representative.
  coarse=area*(old.UPPER+float(np.max(abs(M))))
  if coarse<=remaining:return M,'global-table'if cell else'global-representative',coarse
  if r<=100:
   bound=ext_bound(T,r);cost=area*float(np.max(bound+np.max(abs(M),axis=1)))
   if cost<=remaining:return M,'quadrature-table'if cell else'quadrature-representative',cost
  # No empirical extrapolation. Most significant >100 always exact unless
  # previously validated empirical cell and weighted budget actually permits.
  if mode=='hybrid' and cell is not None:
   c,u,v=cell;cost=area*c['envelope']
   if c['empiricalAccepted']and cost<=remaining:return M,'empirical',cost
  return None,'exact',0.
