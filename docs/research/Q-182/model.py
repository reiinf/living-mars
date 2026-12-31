"""Actual Q170 cold endpoint -> Q164 evolving local column with finite pore gas.
Conditional counterdiffusion only; no geographical permeability or bulk flow."""
from pathlib import Path
import math,sys,importlib.util,json,hashlib
from types import SimpleNamespace
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
v=load('q182_q176','Q-176/model.py');q170=v.q;q164=q170.q164;atm=q170.atm;ground=q170.ground;p=v.p;G,CS,CD,OMEGA=q170.G,q170.CS,q170.CD,q170.OMEGA
R,RV,RI,RL,PR,TM=v.R,v.RV,v.RI,v.RL,v.PR,v.TM;CV=p.cp-R;CVV=p.cpv-RV;OFF=p.vapour_offset+p.href;sha=v.sha
# Scalar Q45 backend algebra, same numerical model but avoids NumPy scalar
# overhead in repeated finite pore phase calls. Independent verifier imports Q176.
def logi(t):return 9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t
def logl(t):
 return 54.842763-6763.22/t-4.210*math.log(t)+.000367*t+math.tanh(.0415*(t-218.8))*(53.878-1331.22/t-9.44523*math.log(t)+.014025*t)
SHIFT=logi(TM)-logl(TM)
def sat(t,kind):return math.exp(logi(t) if kind=='ice' else logl(t)+SHIFT)
def hv(t):return p.cpv*t+OFF
def hc(t,kind):
 if kind=='ice':lat=RV*(5723.265+3.53068*t-.00728332*t*t)
 else:
  z=math.tanh(.0415*(t-218.8));der=6763.22/t**2-4.210/t+.000367+.0415*(1-z*z)*(53.878-1331.22/t-9.44523*math.log(t)+.014025*t)+z*(1331.22/t**2-9.44523/t+.014025)
  lat=RV*t*t*der
 return hv(t)-lat
def at(t,d,w,V,f):
 iv=(1-f)/RI+f/RL;satv=sat(t,'ice' if t<=TM else 'liquid')/(RV*t);va=min(w,max(0.,satv*(V-w*iv)/(1-satv*iv)));c=w-va;void=V-c*iv
 if void<=0:raise ValueError('pore void exhausted')
 e=d*CV*t+va*(hv(t)-RV*t)+c*((1-f)*hc(t,'ice')+f*hc(t,'liquid')-PR*iv)
 return e,va,c*(1-f),c*f,void
def phase(y,V):
 d,w,E=map(float,y)
 if d<=0 or w<0 or V<=w/RI:raise ValueError('finite pore expansion void')
 lo=at(TM,d,w,V,0.)[0];hi=at(TM,d,w,V,1.)[0]
 if E<lo:
  t=brentq(lambda t:at(t,d,w,V,0.)[0]-E,v.LO,TM,xtol=1e-10);_,va,i,l,void=at(t,d,w,V,0.)
 elif E>hi:
  t=brentq(lambda t:at(t,d,w,V,1.)[0]-E,TM,v.HI,xtol=1e-10);_,va,i,l,void=at(t,d,w,V,1.)
 else:
  t=TM;f=brentq(lambda f:at(t,d,w,V,f)[0]-E,0.,1.,xtol=1e-13)if hi-lo>1e-10 else 0.;_,va,i,l,void=at(t,d,w,V,f)
 pd=d*R*t/void;pv=va*RV*t/void
 if pv/(pv+pd)>.02:raise ValueError('outside declared dilute gas path xvap<=.02')
 return np.array([t,va,i,l,void,pd,pv])
def opening(source,cell):
 f=D/'Q-170'/f'{source}.npz';a=np.load(f);idx=int(a['sampleIndex'][-1]);stage=f'stage{idx}_';j=cell
 A=float(a['A'][j]);xyz=a['xyz'][j:j+1];z=a['z'][j:j+1]
 # Actual radius from Q170 archived RF² and coordinates; exact mesh constant.
 radius=math.sqrt(float(a['poreRF2'][j])/float(np.sum(xyz[0,:2]**2)))
 m=SimpleNamespace(n=1,area=np.array([A]),xyz=xyz,radius=radius)
 Q=a['qFinal'][j:j+1].copy();S=a['sFinal'][j:j+1].copy();TD=a['tdFinal'][j:j+1].copy();W=float(a['poreW'][j,0]);oldH=float(a['HFinal'][j,0]);I=float(a['poreFinalI'][j,0]);L=float(a['poreFinalL'][j,0]);Tp=float(a['poreFinalT'][j,0]);V=float(a['poreCapacityVolume'][j,0]);K=float(a['poreConductance'][j,0]);rr=float(a['poreRF2'][j]);rf=OMEGA*rr
 Q,geo=atm.geometry(Q,z,p);origQ=Q.copy();origS=S.copy();Ta=float(geo['T'][0,0]);Pb=float(geo['Pb'][0]);row=Q[0,0];ratio=row[6]*RV/(R*(row[0]-row[5])+RV*row[6]);pv=Pb*ratio;pd=Pb-pv;void=V-I/RI-L/RL;d=pd*void/(R*Ta);w=pv*void/(RV*Ta)
 Econd=(I*(hc(Tp,'ice')-PR/RI) if I else 0.)+(L*(hc(Tp,'liquid')-PR/RL) if L else 0.);U=d*CV*Ta+w*(hv(Ta)-RV*Ta)+Econd
 u=row[1:4]/row[0];mass=d+w;ke=.5*float(u@u);H=d*(p.cp*Ta+ke)+w*(hv(Ta)+ke);mom=mass*u
 if d>=row[0]-row[5] or w>=row[6]:raise ValueError('pore gas donor')
 row[0]-=mass;row[1:4]-=mom;row[4]-=H;row[5]-=w;row[6]-=w;S[0,3]+=radius*np.cross(xyz[0],mom)[2]
 Q,_=atm.geometry(Q,z,p);y=np.array([d,W+w,U]);start=float(a[stage+'record'][1]+a[stage+'record'][0]/2)
 x=dict(source=source,archiveSHA=sha(f),cell=j,stage=idx,m=m,z=z,K=a['K'][j:j+1],Cdeep=a['Cdeep'],mode='night' if 'night' in source else 'day',poreK=K,V=V,path=.5*float(a['poreOverlap'][j,0]),fraction=V/(.5*float(a['poreOverlap'][j,0])),rf=rf,fixed=oldH-Econd+H-(U-Econd),originalW=W,oldH=oldH,originQ=origQ,originS=origS,originTd=TD.copy(),gasDebit=[d,w,H],gasMomentum=mom,initialT=Tp,airT=Ta,tstart=start,day=171.745,groundPhi=float(z[0]*G))
 # Compare old column + exact original selected condensed stock with
 # new finite local column + rigid pore U + fixed reference offset.
 old=q164.book_local(origQ,origS,z,m)/A+np.array([0,W,oldH+G*z[0]*W,rf*W],np.longdouble)
 new=book(Q,S,y,x)
 if np.max(abs(old-new)/np.maximum(1.,abs(old)))>2e-13:raise ArithmeticError(('opening pore stock remap',old-new))
 x['outside0']=np.array(a['whole0'],np.longdouble)-old*A # informational original whole offset; prior TOA already evolved; not used
 return x,Q,S,TD,y
def book(Q,S,y,x):
 A=x['m'].area[0];b=q164.book_local(Q,S,x['z'],x['m'])/A;d,w,U=y;mass=d+w
 b+=np.array([d,w,U+x['fixed']+x['groundPhi']*mass,x['rf']*mass],np.longdouble);return b
def air(Q,x):
 Q,a=atm.geometry(Q,x['z'],p);row=Q[0,0];T=float(a['T'][0,0]);Pb=float(a['Pb'][0]);pv=Pb*RV*row[6]/(R*(row[0]-row[5])+RV*row[6]);return Q,T,Pb,pv
def step(Q,S,TD,y,x,rec,law,micro=10.):
 dt=rec[0];before=book(Q,S,y,x)
 # Advance the actual Q164 two-layer atmosphere, Q126 optics, Q45 surface
 # exchange, and TES multilayer thermal update once. No other Q170 pore
 # reservoir active here: remaining area/layers are outside this experiment.
 qn,sn,td,st,stage=q164.step(Q,S,TD,x,rec,True)
 qn,Ta,Pb,pv=air(qn,x);row=qn[0,0].copy();u=row[1:4]/row[0];ke=.5*float(u@u);ys=y.copy()
 Snew=sn.copy();Ts=float(ground.surface_decode(sn,p,CS,CD)[0][0]);V=x['V'];K=x['poreK']
 totals=np.zeros(8);t=0.;peak=0.;n=0;minpress=math.inf;maxpress=0.;mismatch=0.
 # Split finite pore+substrate heat and binary counterdiffusion. Freeze
 # actual ambient intensive state for this macro step only; donor stocks
 # tracked each substep, then exact actual pressure-coordinate projection.
 # Thermal surface temperature updated via finite Q45 decoder approximation:
 # top surface is cold ice/no liquid in accepted domain, effective derivative
 # from actual Q45 enthalpy state; exact inverse recomputed at end.
 E0=float(sn[0,1]);F=float(sn[0,0]);surface=lambda E:brentq(lambda t:CS*t+F*hc(t,'ice')-E,v.LO,TM,xtol=1e-10)
 for _ in range(math.ceil(dt/micro)):
  h=min(micro,dt-t)
  if h<=0:break
  ph=phase(ys,V);ts=surface(float(Snew[0,1]));heat=K*h*(ts-ph[0]);ys[2]+=heat;Snew[0,1]-=heat;ph=phase(ys,V)
  pp=float(ph[-2]+ph[-1]);T=.5*(ph[0]+Ta);press=.5*(pp+Pb);mis=abs(pp-Pb)/max(pp,Pb)
  minpress=min(minpress,pp);maxpress=max(maxpress,pp);mismatch=max(mismatch,mis)
  if law=='measured':raise ValueError('actual Q20 pressure and temperature outside lab support')
  dm=0.;md=0.;ev=0.;ed=0.;Dcoef=0.;dx=ph[-1]/pp-pv/Pb
  if law!='sealed':
   if mis>.1:raise ValueError('pressure mismatch >10%: missing bulk conductance')
   mod=v.MOD['F_molecular' if law=='F' else 'B_bosanquet'];f=mod['reference_molecular_fraction'];Dcoef=mod['Dref_m2_s']/(f*press/v.REF*(v.TR/T)**1.5+(1-f)*(v.TR/T)**.5)
   # Hypothetical common-pressure binary flux; original D_bulk includes porosity.
   dm=x['fraction']*Dcoef/x['path']*press/(RV*T)*dx*h;md=dm*RV/R
   # Donor checks against instantaneous phases and finite actual macro column.
   if dm>ph[1]+1e-15 or -dm>row[6] or md>row[0]-row[5] or -md>ys[0]:raise ValueError('finite pore/air donor: refine microstep')
   ev=dm*(hv(ph[0]) if dm>=0 else hv(Ta)+ke)
   ed=md*(p.cp*Ta+ke if md>=0 else p.cp*ph[0])
   # Gas entering pore loses relative KE to the pore energy book; outgoing
   # gas is at rest relative to substrate. Reaction angular momentum goes
   # into original Q45 ground relative J, exactly as surface exchange.
   mom=-(max(md,0.)+max(-dm,0.))*u
   row[0]+=dm-md;row[5]+=dm;row[6]+=dm;row[4]+=ev-ed;row[1:4]+=mom
   Snew[0,3]-=x['m'].radius*np.cross(x['m'].xyz[0],mom)[2]
   ys+=np.array([md,-dm,-ev+ed])
  totals+=np.array([heat,dm,md,ev,ed,max(dm,0.),max(-dm,0.),h]);peak=max(peak,abs(dx));t+=h;n+=1
 if abs(t-dt)>1e-8:raise ArithmeticError('microstep time')
 # Enforce actual finite receiver, not an infinite dry boundary. Lagged
 # ambient gradient is accepted only with tiny depletion / perturbation.
 if abs(totals[1])>1e-3*qn[0,0,6] or abs(totals[2])>1e-3*(qn[0,0,0]-qn[0,0,5]):raise ValueError('macro ambient lag exceeds 0.1% constituent; refine')
 raw=qn.copy();raw[0,0]=row;out,_=atm.geometry(raw,x['z'],p)
 acc=q170.coupled.account(qn,out,x['z'],x['m'],OMEGA,p);finalPhase=phase(ys,V);ST,_,SL=ground.surface_decode(Snew,p,CS,CD)
 after=book(out,Snew,ys,x);diff=after-before;diff[2]-=np.longdouble(st['toa']/x['m'].area[0])
 if np.max(abs(diff)/np.maximum(1.,abs(before)))>3e-11:raise ArithmeticError(('combined local dry/water/energy/J',diff))
 return out,Snew,td,ys,dict(stage=stage,toa=st['toa']/x['m'].area[0],totals=totals,phase=finalPhase,soilT=float(ST[0]),soilL=float(SL[0]),preQ=qn,preS=sn,raw=raw,pressureWork=acc['work'],pressurePhi=acc['phi'],pressureRange=[minpress,maxpress],maxMismatch=mismatch,res=np.asarray(diff,float),micros=n,gradient=peak,groundFall=float(st['settled'][0]),groundEvap=float(st['evap'][0]),groundDep=float(st['dep'][0]))
