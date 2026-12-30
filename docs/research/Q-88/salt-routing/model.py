"""Finite selective surface routing in a conditional NaCl phase stand.
Q80/Q74 water reference; Q46 binary phase, Q58 constant density mobile proxy.
"""
from pathlib import Path
import sys,importlib.util,math
from dataclasses import dataclass
import numpy as np
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent;P=HERE.parents[1]
def load(name,f):
 s=importlib.util.spec_from_file_location(name,P/f);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q88_q80','Q-80/model.py');salt=load('q88_q46','Q-46/cold-salt/model.py');b=q.q74;g=q.G;rho=q.RHO;TM=q.TM;HL=q.HL;HI=q.HI;CS=salt.CS;CW=salt.CW;TE=salt.TE;MW=salt.MW
# Q46 temperature depression relative to pure melt, aligned by 0.01K to Q80 triple point.
def hliq(t):return HL+CW*t if t<0 else float(np.interp(TM+t,q.q51.TLIQ,q.q51.HLIQ))
def hice(t):return float(np.interp(TM+t,q.q51.TICE,q.q51.HICE))
def hydro(L,A):return q.hydro(L,A,g)
@dataclass(frozen=True)
class Cell:
 W:float;S:float;C:float;A:float;Hs:float=0.;Hh:float=-1800.;Cph:float=130.
 def stem(self):return salt.Stand(self.W,self.S,self.C,self.Hs,self.Hh,self.Cph)
 def check(self):
  self.stem().check()
  if not math.isfinite(self.A) or self.A<=0:raise ValueError('area')
 def assemblage(self,t):
  if not -35<=t<=310-TM:raise ValueError('supported phase T')
  if t<=0:return self.stem().phase(t)
  if self.W==0:return salt.Phases(0,0,0,0,0,self.S)
  if self.S/(self.W+self.S)>.20:raise ValueError('warm dilute branch only; no peritectic crossing')
  return salt.Phases(self.W,self.S,0,0,0,0)
 def energy(self,t,p):
  # Q80 water absolute reference, Q46 salt/solid references. Hydrate contains ice-reference water.
  L=p.liquid_water+p.dissolved_salt
  E=p.liquid_water*hliq(t)+p.ice*hice(t)+p.dissolved_salt*CS*t+p.halite*(CS*t-self.Hs)+p.hh_water*HI-p.hh_salt*self.Hs+(p.hh_salt/MW)*(self.Hh+self.Cph*t)+self.C*t
  return E+hydro(L,self.A)
 def state(self,t,p):
  W,S=p.totals()
  if min(vars(p).values())<0 or abs(W-self.W)>1e-11 or abs(S-self.S)>1e-11:raise ValueError('phase mass')
  L=p.liquid_water+p.dissolved_salt
  return dict(t=t,**vars(p),mobile=L,hydro=hydro(L,self.A),E=self.energy(t,p),hW=hliq(t) if L else 0.,hS=CS*t if L else 0.)
 def solve(self,E):
  self.check()
  if not math.isfinite(E):raise ValueError('finite energy')
  if self.S==0:
   T,L,h,hp,th=q.phase(self.W,E,self.C,self.A)
   if T<TM-35-1e-10:raise ValueError('cold salt common bracket')
   return self.state(T-TM,salt.Phases(L,0.,self.W-L,0.,0.,0.))
  st=self.stem();lo=st.solid();hi=st.high(TE);e0=self.energy(TE,lo);e1=self.energy(TE,hi)
  if e1<e0-1e-8:raise ValueError('negative latent gap')
  def inv(a,z,f):
   ea=self.energy(a,f(a));ez=self.energy(z,f(z))
   if E<ea-1e-7 or E>ez+1e-7:raise ValueError('outside phase energy')
   t=a if E<=ea else z if E>=ez else brentq(lambda t:self.energy(t,f(t))-E,a,z,xtol=5e-15)
   return self.state(t,f(t))
  if E<e0:return inv(-35,TE,lambda t:lo)
  if E<=e1 and e1>e0:
   # Q46 latent interpolation is affine in *thermal* energy, but Q80
   # mobile solution hydrostatic energy is quadratic in the melt fraction.
   a=hydro(hi.liquid_water+hi.dissolved_salt,self.A);bb=e1-e0-a;d=max(0.,E-e0)
   if bb<=0:raise ValueError('nonpositive thermal latent gap')
   f=min(1.,2*d/(bb+math.sqrt(bb*bb+4*a*d)))
   return self.state(TE,lo.blend(hi,f))
  end=self.energy(0.,st.high(0.))
  if E<=end:
   # Near pure water the ice-liquidus is extremely steep as E(T). Invert
   # on mobile water mass in that interval, deriving T from the actual
   # Q46 piecewise liquidus. It avoids losing energy to tiny T roundoff.
   xb=self.S/(self.W+self.S)
   if self.W>0 and xb<salt.XE:
    def ti(L):
     x=100*self.S/(L+self.S)
     for (a,y),(z,w) in zip(salt.TRAIN,salt.TRAIN[1:]):
      if y<=x<=w+1e-12:return -(a+(z-a)*(x-y)/(w-y))
     raise ValueError('inverse binary liquidus')
    def ph(L):return salt.Phases(L,self.S,self.W-L,0.,0.,0.)
    L0=hi.liquid_water;TL=ti(self.W);EL=self.energy(TL,ph(self.W))
    if E<=EL:
     L=L0 if E<=self.energy(TE,ph(L0)) else self.W if E>=EL else self.W*brentq(lambda f:self.energy(ti(f*self.W),ph(f*self.W))-E,L0/self.W,1.,xtol=np.nextafter(0.,1.),maxiter=500)
     return self.state(ti(L),ph(L))
   # Actual binary partition with guard at phase boundaries; strictly increasing energy.
   points=[TE,0.,*[-a for a,y in salt.TRAIN if 0<a<-TE]];xb=self.S/(self.W+self.S)
   for f in (salt.ice_x,salt.hh_x):
    if (f(TE)-xb)*(f(0)-xb)<0:points.append(brentq(lambda t:f(t)-xb,TE,0))
   es=[self.energy(t,st.high(t)) for t in sorted(set(points))]
   if any(y<=x for x,y in zip(es,es[1:])):raise ValueError('nonmonotone branch')
   return inv(TE,0.,st.high)
  # Avoid pretending warm hydrate dissolution/saturated brine chemistry is implemented.
  if self.W>0 and self.S/(self.W+self.S)>.20:raise ValueError('warm dilute branch only')
  return inv(0.,310-TM,self.assemblage)

class Routing(q.q69.Routing):
 def __init__(self,grid,source,W,S,T,C,Hs=0.,Hh=-1800.,Cph=130.):
  if not isinstance(source,b.Ice) or source.cell>=grid.area.size or not grid.valid.ravel()[source.cell]:raise ValueError('source cell')
  self.source=source;self.hs=Hs;self.hh=Hh;self.cp=Cph
  def arr(x):return np.broadcast_to(np.asarray(x,float),grid.shape).ravel().copy()
  self.W=arr(W);self.S=arr(S);self.T=arr(T);self.C=arr(C)
  if not np.all(np.isfinite(self.W+self.S+self.T+self.C)) or np.any((self.W+self.S)[~grid.valid.ravel()]!=0):raise ValueError('finite inputs')
  self.E=np.empty_like(self.W);mobile=[]
  for i,A in enumerate(grid.area):
   c=Cell(self.W[i],self.S[i],self.C[i],A,Hs,Hh,Cph);c.check();t=self.T[i]-TM;p=c.assemblage(t);s=c.state(t,p);self.E[i]=s['E'];mobile.append(s['mobile'])
  self.initial_mobile=np.array(mobile)
  super().__init__(grid,self.initial_mobile.reshape(grid.shape)/rho,())
  for a in (self.W,self.S,self.T,self.C,self.E,self.initial_mobile):a.flags.writeable=False
 def simulate(self,powers,bank,duration,thermal_dt,route_dt,enabled=True,record=4):
  if not all(math.isfinite(x) for x in (bank,duration,thermal_dt,route_dt)) or not 0<=bank<=1e15 or min(duration,thermal_dt,route_dt)<=0 or duration/min(thermal_dt,route_dt)>1e6 or type(record)!=int or not 1<=record<=1000 or type(enabled)!=bool:raise ValueError('finite schedule')
  powers=tuple(powers)
  if any(not isinstance(x,b.Power) or x.end_s>duration for x in powers) or any(y.start_s<x.end_s for x,y in zip(powers,powers[1:])):raise ValueError('power intervals')
  W=self.W.copy();S=self.S.copy();E=self.E.copy();A=self._g.area;z=self._g.z;C=self.C;v=self.initial_mobile.copy()/rho;grid=self._g
  def box(i):return Cell(W[i],S[i],C[i],A[i],self.hs,self.hh,self.cp)
  states=[box(i).solve(E[i]) for i in range(len(W))];v[:]=[s['mobile']/rho for s in states]
  source=b.Packet(self.source,g);bank0=bank;source0=source.state();mass0=self.source.mass_kg+float(W.sum());salt0=float(S.sum());thermal0=source0['thermal_J']+float(sum(E[i]-states[i]['hydro'] for i in range(len(W))))
  def mechanical(s):return g*(self.source.bed_m*s['water_kg']+float(np.dot(z,W+S)))+s['hydro_J']+sum(x['hydro'] for x in states)
  mech0=mechanical(source0);Dsrc=Dface=Dnative=Hsrc=Hp=delivered=debit=grossW=grossS=0.;t=last=0.;step=0;rows=[];events=[]
  def eq(i,expected_mobile):
   nonlocal Hp
   s=box(i).solve(E[i]);
   if abs(s['E']-E[i])>1e-7+1e-12*max(1.,abs(E[i])):raise ValueError(('phase inverse residual',i,s['E']-E[i],E[i],s['t'],W[i],S[i],C[i]))
   states[i]=s;Hp+=s['hydro']-hydro(expected_mobile,A[i]);v[i]=s['mobile']/rho
  def row():
   a=source.state();ph={k:float(sum(s[k] for s in states))for k in ('liquid_water','dissolved_salt','ice','hh_water','hh_salt','halite')};thermal=a['thermal_J']+sum(E[i]-states[i]['hydro'] for i in range(len(W)));M=mechanical(a)
   rows.append(dict(t=t,source=a,phases=ph,W_error=a['water_kg']+float(W.sum())-mass0,S_error=float(S.sum())-salt0,bank=bank,delivered=delivered,source_debit=debit,gross_W=grossW,gross_S=grossS,Dsrc=Dsrc,Dface=Dface,Dnative=Dnative,Hsrc=Hsrc,Hp=Hp,thermal_error=thermal+Hsrc+Hp-thermal0-delivered,mechanical_error=M+Dsrc+Dface-mech0-Hsrc-Hp,total_error=M+thermal+Dsrc+Dface+bank-mech0-thermal0-bank0))
  thermal=set([min(duration,j*thermal_dt) for j in range(1,math.ceil(duration/thermal_dt)+1)]+[p for f in powers for p in (f.start_s,f.end_s) if p>0]);rec=set(np.linspace(0,duration,record+1).tolist());targets=sorted({0.,duration,*thermal,*rec});row()
  for target in targets[1:]:
   while t<target:
    dt=min(route_dt,target-t)
    for a,c,d,w in (self._full if step%2==0 else self._full[::-1]):
     if not len(a):continue
     va=v[a].copy();vc=v[c].copy();acc=np.zeros(3);self._native(v,z,A,a,c,d,w,len(a),dt,self.p.nu,self.p.n,g,acc);Dnative+=float(acc[0])*g*rho
     for k in np.flatnonzero((v[a]!=va)|(v[c]!=vc)):
      i,j=int(a[k]),int(c[k]);oi,oj=float(va[k]),float(vc[k]);s,r,oldv=(i,j,oi) if v[i]<oi else (j,i,oj)
      dm=(oldv-v[s])*rho;st=states[s];sr=states[r];L=st['mobile'];R=sr['mobile']
      if not 0<dm<=L+1e-12*max(1.,L):raise ValueError('mobile stock')
      dm=min(dm,L);dw=dm*(st['liquid_water']/L);ds=dm-dw
      # Split each debit from finite donor component inventory, account only actual mass.
      if dw>W[s]+1e-12 or ds>S[s]+1e-12:raise ValueError('phase inventory')
      dw=min(dw,W[s],st['liquid_water']);ds=min(ds,S[s],st['dissolved_salt']);dm=dw+ds
      if dm<=0:raise ValueError('representable debit')
      hs=hydro(L,A[s])-hydro(L-dm,A[s]);hr=hydro(R+dm,A[r])-hydro(R,A[r]);en=dw*st['hW']+ds*st['hS']
      D=g*(z[s]-z[r])*dm+hs-hr
      if D < -1e-10:raise ValueError('negative dissipation')
      W[s]-=dw;W[r]+=dw;S[s]-=ds;S[r]+=ds;E[s]-=en+hs;E[r]+=en+hr;Dface+=D;grossW+=dw;grossS+=ds;eq(s,L-dm);eq(r,R+dm)
    nt=target if dt==target-t else t+dt
    if nt<=t:raise ValueError('stagnation')
    t=nt;step+=1
   if target in thermal:
    req=math.fsum(f.watts*max(0.,min(f.end_s,target)-max(f.start_s,last)) for f in powers);last=target
    got,delta=source.heat(req,bank);bank-=got;delivered+=got;Hsrc+=delta
    before=source.state();i=self.source.cell;L=states[i]['mobile'];r=source.release(grid,v,enabled);dm=r['debit_kg']
    if dm>0:
     W[i]+=dm;E[i]+=r['carried_J']+hydro(L+dm,A[i])-hydro(L,A[i]);Hp+=source.state()['hydro_J']-(before['hydro_J']-r['hydro_release_J']);eq(i,L+dm)
    else:v[i]=L/rho
    Dsrc+=r['diss_J'];debit+=dm;events.append(dict(t=t,heat=got,**r))
   if target in rec or target==duration:row()
  f={k:np.array([s[k] for s in states]).reshape(grid.shape) for k in ('t','liquid_water','dissolved_salt','ice','hh_water','hh_salt','halite')};f.update(E=E.reshape(grid.shape),W=W.reshape(grid.shape),S=S.reshape(grid.shape))
  return dict(fields=f,rows=rows,events=events,steps=step,initial=dict(W=mass0,S=salt0,E=thermal0+mech0+bank0),max_error={k:max(abs(r[k]) for r in rows) for k in ('W_error','S_error','thermal_error','mechanical_error','total_error')})
