"""Finite conditional rigid-volume pore + gas escrow stand on actual Q170 states.
No geographic gas permeability, pressure-gradient gas flow, or field vent claim."""
from pathlib import Path
import sys,importlib.util,math,json,hashlib
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q=load('q176_q170','Q-170/model.py');p=q.p;g=q.ground
R, RV=p.R,p.Rv;TM=g.Tm;LO,HI=g.Tlo,g.Thi;RI,RL=917.,1000.;PR=611.657
FIT=json.load(open(D/'Q-20/model/chamber-results.json'));MOD=FIT['gradient_and_resistance_sensitivity'][0]['models']
# Q20 reference constants extracted directly from original module.
Q20=load('q176_q20','Q-20/model/ice_front.py');TR,REF=Q20.TREF,Q20.PREF
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def h(T,phase):return float(g.hv(T,p) if phase=='v' else g.hs(T,phase,p))
def primitive(T,d,w,V,liquid):
 # Exact ideal gas and finite volume; Q45 condensed approximation minus
 # reference pressure volume (negligible compressibility). With condensed
 # density fixed, gas void changes automatically in phase/energy root.
 rho=RL if liquid else RI; kind='liquid' if liquid else 'ice'
 sat=float(g.sat(T,kind))/(RV*T)
 vapor=min(w,max(0.,sat*(V-w/rho)/(1-sat/rho)))
 c=w-vapor;void=V-c/rho
 if void<=0:raise ValueError('no gas void')
 U=d*(p.cp-R)*T+vapor*(h(T,'v')-RV*T)+c*(h(T,kind)-PR/rho)
 return U,vapor,c,void
def phase(d,w,U,V):
 if min(d,w,V)<0 or d<=0 or V<=w/RI:raise ValueError('invalid finite rigid phase stock')
 em,vm,cm,vom=primitive(TM,d,w,V,False);ep,vp,cp,vop=primitive(TM,d,w,V,True)
 if U<em:
  T=brentq(lambda T:primitive(T,d,w,V,False)[0]-U,LO,TM,xtol=1e-10);_,v,i,void=primitive(T,d,w,V,False);l=0.
 elif U>ep:
  T=brentq(lambda T:primitive(T,d,w,V,True)[0]-U,TM,HI,xtol=1e-10);_,v,l,void=primitive(T,d,w,V,True);i=0.
 else:
  T=TM
  # At triple point vapor saturation and exact volume constraint with prescribed
  # ice fraction; solve energy along mixture, not interpolation of volume.
  def mix(f):
   rhoinv=(1-f)/RI+f/RL;sat=float(g.sat(TM,'ice'))/(RV*TM)
   v=min(w,sat*(V-w*rhoinv)/(1-sat*rhoinv));c=w-v
   E=d*(p.cp-R)*T+v*(h(T,'v')-RV*T)+c*((1-f)*h(T,'ice')+f*h(T,'liquid')-PR*rhoinv)
   return E,v,c*(1-f),c*f,V-c*rhoinv
  if ep-em<1e-10: _,v,i,l,void=mix(0.)
  else:
   f=brentq(lambda f:mix(f)[0]-U,0,1,xtol=1e-13);_,v,i,l,void=mix(f)
 pd=d*R*T/void;pv=v*RV*T/void
 if pv/(pd+pv)>.02:raise ValueError('outside declared dilute gas path xvap<=.02')
 return np.array([T,v,i,l,void,pd,pv])
def opening(source='fast_day',stage=73,cell=0,dry=False):
 file=D/'Q-170'/f'{source}.npz';a=np.load(file);pref=f'stage{stage}_';k=0
 A=float(a['A'][cell]);W=float(a['poreW'][cell,k]);I=float(a[pref+'poreI'][cell,k]);L=float(a[pref+'poreL'][cell,k]);Tp=float(a[pref+'poreT'][cell,k]);oldH=float(a[pref+'poreH1'][cell,k]);V=float(a['poreCapacityVolume'][cell,k]);K=float(a['poreConductance'][cell,k]);soil=a[pref+'postPoreS'][cell].copy()
 qcol=a[pref+'q1'][cell:cell+1];qc,geo=q.atm.geometry(qcol,a['z'][cell:cell+1],p);Ta=float(geo['T'][0,0]);pressure=float(geo['Pb'][0]);row=qc[0,0];ratio=row[6]*RV/(R*(row[0]-row[5])+RV*row[6]);pv=pressure*ratio;pd=pressure-pv
 # A declared 0.1 m near-bottom chamber (same scale as Q122), gas only.
 # Initial pore gas volume filled by debiting exact actual atmosphere species.
 # Actual dry and vapor mass available is archived column, no condensed removal.
 Va=.1;void=V-(I/RI+L/RL if not dry else 0.);d0=pd/(R*Ta);v0=pv/(RV*Ta)
 dp,wp=d0*void,v0*void;da,wa=d0*Va,v0*Va
 assert dp+da<row[0]-row[5] and wp+wa<row[6] and void>0
 # State uses Q45 U for actual original condensed masses/T; the old Q51
 # gauge/load difference is a fixed offset, not an available energy reservoir.
 Econd=(I*(h(Tp,'ice')-PR/RI) if I else 0.)+(L*(h(Tp,'liquid')-PR/RL) if L else 0.)
 if dry:W=0.;Econd=0.;K=0.
 up=dp*(p.cp-R)*Ta+wp*(h(Ta,'v')-RV*Ta)+Econd
 ua=da*(p.cp-R)*Ta+wa*(h(Ta,'v')-RV*Ta)
 # Outside escrow holds old state minus extracted mass, H, J; U difference
 # pressure-volume transform and removed co-moving KE are fixed book terms.
 u=row[1:4]/row[0];debit=dp+da;water=wp+wa;mass=debit+water
 removedH=debit*p.cp*Ta+water*h(Ta,'v')+.5*mass*float(u@u)
 qRemain=row.copy();qRemain[0]-=mass;qRemain[1:4]-=mass*u;qRemain[4]-=removedH;qRemain[5]-=water;qRemain[6]-=water
 offset=oldH-Econd if not dry else oldH
 return dict(source=source,archiveSHA=sha(file),stage=stage,cell=cell,A=A,W=W,oldW=float(a['poreW'][cell,k]),oldH=oldH,Tp=Tp,Ta=Ta,pressure=pressure,initialPV=pv,V=V,Va=Va,K=K,soil=soil,qRow=row,qRemain=qRemain,gasDebit=np.array([debit,water,removedH]),fixedGauge=offset,fixedHtoU=removedH-(up+ua-Econd),front=float(a['poreFront'][cell]),path=.5*float(a['poreOverlap'][cell,k]),fraction=float(a['poreCapacityVolume'][cell,k]/(.5*a['poreOverlap'][cell,k])),state=np.array([dp,wp+W,up,da,wa,ua,soil[1]]),dry=dry)
def solve(y,x):
 Pp=phase(*y[:3],x['V']);Pa=phase(*y[3:6],x['Va'])
 soil=x['soil'].copy();soil[1]=y[6];Ts=float(g.surface_decode(soil[None,:],p,q.CS,q.CD)[0][0])
 return Pp,Pa,Ts
def coeff(x,Ph,Ah,law):
 if law=='sealed':return 0.
 T=.5*(Ph[0]+Ah[0]);press=.5*(sum(Ph[-2:])+sum(Ah[-2:]))
 if law=='measured':
  # Strict calibration support, not even a fitted extrapolation.
  domain=FIT['P_and_T_domain_beads']
  raise ValueError(f'actual pressure {press:.1f} Pa beyond measured Q20 5899 Pa; no field vent coefficient')
 m=MOD['F_molecular' if law=='F' else 'B_bosanquet']
 frac=m['reference_molecular_fraction'];return m['Dref_m2_s']/(frac*press/REF*(TR/T)**1.5+(1-frac)*(TR/T)**.5)
def advance(y,x,dt,law):
 # Closed finite soil heat, gas pore and chamber. Explicit thermal contact
 # stability is guarded by small dt, exact energy debit once.
 Ph,Ah,Ts=solve(y,x);z=y.copy();heat=x['K']*dt*(Ts-Ph[0]);z[2]+=heat;z[6]-=heat
 Ph,Ah,Ts=solve(z,x);D=coeff(x,Ph,Ah,law);pp=sum(Ph[-2:]);pa=sum(Ah[-2:])
 # Equimolar counterdiffusion, conditional common-pressure approximation.
 # No pressure-gradient bulk flow or thermal transpiration. Reject large
 # pressure mismatch rather than calling this a physically calibrated vent.
 if law!='sealed' and abs(pp-pa)/max(pp,pa)>.1:raise ValueError('pressure mismatch >10%: missing bulk gas conductance')
 # distinguish D_bulk already includes porosity; multiply by conditional
 # exposed footprint once, not void/porosity again. No chamber R0 imported.
 T=.5*(Ph[0]+Ah[0]);conc=.5*(pp+pa)/(RV*T)
 dx=Ph[-1]/pp-Ah[-1]/pa
 dm=x['fraction']*D/x['path']*conc*dx*dt
 # vapor entering receiver has source enthalpy; equimolar dry return.
 md=dm*RV/R
 if dm>=0: ev=dm*h(Ph[0],'v');ed=md*p.cp*Ah[0]
 else:ev=dm*h(Ah[0],'v');ed=md*p.cp*Ph[0]
 if dm>Ph[1] or -dm>Ah[1] or md>z[3] or -md>z[0]:raise ValueError('explicit finite gas donor crossed; reduce timestep')
 z[:6]+=np.array([md,-dm,-ev+ed,-md,dm,ev-ed]);P1,A1,T1=solve(z,x)
 return z,np.array([heat,dm,md,ev,ed,D,dx,pp,pa,Ph[1],Ah[1]])
