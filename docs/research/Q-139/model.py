"""Finite conditional particle-number tracer carried by actual Q121 fluxes.
No feedback to water equilibrium, drag, EOS or radiation. No nucleation rate.
"""
from pathlib import Path
import importlib.util,sys,numpy as np
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q133=load('q139_q133',D/'Q-133/model.py');q121=q133.q121;q127=q133.q127;q108=q121.q108
# One inseparable dust core per number. Hypothetical spherical core only.
RD=0.1e-6;RHO_D=2500.;RHO_I=917.;MD=4*np.pi/3*RD**3*RHO_D
LIMIT=1e-6;TINY=1e-12
def ice(q):
 return np.maximum(0,(q[:,:,5]-q[:,:,6])-q[:,:,7])
def validate(n,g,q):
 if n.shape!=q.shape[:2]+(2,) or g.shape!=(len(q),) or not np.isfinite(n).all() or not np.isfinite(g).all() or np.min(n)<0 or np.min(g)<0:raise ValueError('finite nonnegative single dust inventory')
 if np.max(n.sum(-1)*MD/(q[:,:,0]-q[:,:,5]))>LIMIT:raise ValueError('hypothetical passive dust mass exceeds 1 ppm dry inventory')
def phase(n,I):
 # Explicit all-available assignment at a cloud-bearing endpoint; not a
 # nucleation law. Complete ice loss deactivates; partial loss retains cores.
 # Undersupplied ice remains unassigned rather than creating new particles.
 n=n.copy();active=I>TINY
 change=np.where(active,n[:,:,0],-n[:,:,1]);n[:,:,0]-=change;n[:,:,1]+=change
 return n,change
def radius(n,I):
 valid=(I>TINY)&(n[:,:,1]>0);r=np.zeros_like(I);mass=np.zeros_like(I)
 mass[valid]=I[valid]/n[:,:,1][valid];r[valid]=np.cbrt(3*mass[valid]/(4*np.pi*RHO_I)+RD**3)
 return r,mass,(I>TINY)&~valid
def advance(n,g,qs,m,dt,mix,fall,settle,F):
 # qs: opening, mixed, fallen, heated, ground-exchanged, horizontal final.
 # Mass and number use same donor fractional loss on exchange/transport.
 a,b,c,d,e,f=qs
 validate(n,g,a);n,init=phase(n,ice(a));opening=n.copy();g=g.copy()
 sf=mix[:,None]/a[:,:,0];dp=n[:,0]*sf[:,0,None]-n[:,1]*sf[:,1,None]
 n[:,0]-=dp;n[:,1]+=dp;n,mix_phase=phase(n,ice(b));mixed=n.copy()
 def frac(x,I):
  if np.any(x<0) or np.any(x>I+1e-10):raise ValueError('settling donor overdraw')
  return np.clip(np.divide(x,I,out=np.zeros_like(x),where=I>0),0,1)
 fallN=n[:,1,1]*frac(fall,ice(b)[:,1]);n[:,1,1]-=fallN;n[:,0,1]+=fallN;n,fall_phase=phase(n,ice(c));fallen=n.copy()
 n,heat_phase=phase(n,ice(d));heated=n.copy()
 settleN=n[:,0,1]*frac(settle,ice(d)[:,0]);n[:,0,1]-=settleN;g+=settleN;n,ground_phase=phase(n,ice(e));local=n.copy()
 # Actual Q121/Q108 bulk face mass, same donor concentration. Neither
 # replaces dry constituent stocks nor uses gas-only pressure as mass.
 l,r=m.l,m.r;j=np.arange(2)[None,:];don=np.where(F>=0,l[:,None],r[:,None]);A=m.area
 Nf=F[:,:,None]*n[don,j]/e[don,j,0,None]
 loss=np.zeros_like(n);np.add.at(loss,l,np.maximum(Nf,0));np.add.at(loss,r,np.maximum(-Nf,0))
 bound=dt*loss/A[:,None,None]
 if np.any(bound>n*(1+1e-13)):raise ValueError('aggregate number donor overdraw')
 flux=np.zeros_like(n);np.add.at(flux,l,-Nf);np.add.at(flux,r,Nf)
 n=n+dt*flux/A[:,None,None]
 if np.min(n)<0:raise ValueError('negative transported number')
 advected=n.copy();n,adv_phase=phase(n,ice(f));validate(n,g,f)
 rad,mp,unassigned=radius(n,ice(f))
 return n,g,dict(opening=opening,mixN=dp,mixed=mixed,fallen=fallen,heated=heated,local=local,advected=advected,phase=np.stack([init,mix_phase,fall_phase,heat_phase,ground_phase,adv_phase]),fallN=fallN,settleN=settleN,numberFace=Nf,radius=rad,iceMassPerParticle=mp,unassigned=unassigned.astype(float),ice=np.stack([ice(x) for x in qs]),mass=np.stack([x[:,:,0] for x in qs]))
def step(q,C,s,n,g,z,m,rec,opts):
 dt=rec[0];Rs=opts['Rs'];cp=opts['Cps'];om=opts['omega'];K=opts['K'];r=opts['r'];k=opts['k'];fall=opts['fall'];settle=opts['settle']
 a=q.copy();q,C1,vd=q121.vertical(q,C,z,m,dt,K,r,fall,om,Rs,cp)
 mix=a.copy();mix[:,0]-=vd['mixPacket'];mix[:,1]+=vd['mixPacket'];mix,_=q121.geometry(mix,C1,z,Rs,cp)
 b=mix;c=q.copy();q,s,hd,_,_=q133.heat(q,C1,s,z,m,rec,Rs,cp,opts['mode']);d=q.copy()
 q,s,gd,_=q127.exchange(q,C1,s,z,m,dt,k,r,settle,Rs,cp);e=q.copy()
 q,C1,fd=q121.horizontal(q,C1,z,m,dt,om,Rs,cp)
 n,g,nd=advance(n,g,[a,b,c,d,e,q],m,dt,vd['mixMass'],vd['fallMass'],gd['ice_settled'],fd['F'])
 return q,C1,s,n,g,dict(**nd,mixMass=vd['mixMass'],fallMass=vd['fallMass'],settleMass=gd['ice_settled'],F=fd['F'],FX=fd['FX'],ASR=hd['ASR'],OLR=hd['OLR'],St=fd['St'])
