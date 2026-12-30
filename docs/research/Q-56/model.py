"""Finite conditional GRS spatial accessible-water bank; no real atmospheric dynamics."""
import importlib.util,sys,json,math
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
q51=load('q56_q51',P.parent/'Q-51/model.py')
pw=q51.pw;th=pw.thermo;tm=th.TM
geo=load('q56_geo',P.parent/'Q-33/sphere/model.py')
RADIUS=3396190.;G=pw.G;CP=735.;DRY_R=pw.RD;RV=pw.Rv
PAR=th.Parameters(R=DRY_R,cp=CP,Tmax=310.)
ORBIT=json.loads((P/'forcing.json').read_text())
# Exact Q45 primitive samples; linear inverse tables are numerical acceleration only.
ti=np.linspace(155.,tm,6001);tl=np.linspace(tm,310.,2001)
def tables(tt,kind):
 return np.array(th.phase_enthalpy(tt,kind,PAR)),np.array(th.phase_enthalpy(tt,'vapour',PAR)),np.array(th.psat(tt,kind))
hi,hvi,pi=tables(ti,'ice');hl,hvl,pl=tables(tl,'liquid')
def capacity_p(D,e):
 # Actual Q48 dry-column-weight quadratic, surface condensed mass absent from atmospheric weight.
 x=e/G;b=D-x;c=x*DRY_R/RV*D;q=np.hypot(b,2*np.sqrt(c))
 return np.where(b>=0,2*c/(q+b),(q-b)/2)
def properties(T,kind,D,W):
 a,b,c,ts=(hi,hvi,pi,ti) if kind=='ice' else (hl,hvl,pl,tl)
 hc=np.interp(T,ts,a);hv=np.interp(T,ts,b);v=np.minimum(W,capacity_p(D,np.interp(T,ts,c)))
 return CP*D*T+v*hv+(W-v)*hc,v
def equilibrium(D,W,E):
 if np.any(~np.isfinite(W+E)) or np.any(W<0) or not np.isfinite(D) or D<=0:raise ValueError('finite column')
 ei,vt=properties(tm,'ice',D,W);el,vt2=properties(tm,'liquid',D,W)
 if np.any(abs(vt-vt2)>1e-10):raise ValueError('triple continuity')
 left=E<ei;right=E>el
 if np.any(E<properties(155.,'ice',D,W)[0]-1e-7) or np.any(E>properties(310.,'liquid',D,W)[0]+1e-7):raise ValueError('energy outside Q45 bracket')
 lo=np.where(left,155.,tm);up=np.where(right,310.,tm)
 for _ in range(34):
  t=(lo+up)/2
  h=np.where(left,properties(t,'ice',D,W)[0],properties(t,'liquid',D,W)[0])
  high=h>E;lo=np.where(high,lo,t);up=np.where(high,t,up)
 T=(lo+up)/2
 V=np.where(left,properties(T,'ice',D,W)[1],properties(T,'liquid',D,W)[1])
 L=np.where(right,W-V,np.where(left,0.,np.divide((E-ei)*(W-vt),el-ei,out=np.zeros_like(W),where=el>ei)))
 L=np.clip(L,0.,W-V);I=W-V-L
 return T,V,I,L
def exact_enthalpy(D,T,V,I,L):
 # Reconstruction using independent actual primitives; do not evaluate liquid branch below Tm/ice above Tm.
 return CP*D*T+V*th.phase_enthalpy(T,'vapour',PAR)+I*th.phase_enthalpy(np.minimum(T,tm),'ice',PAR)+L*th.phase_enthalpy(np.maximum(T,tm),'liquid',PAR)
def sun(x,g):
 d=g['decl'];s=g['S'];a=x*np.sin(d);b=np.sqrt(1-x*x)*np.cos(d);h=np.arccos(np.clip(-a/b,-1,1))
 return s/np.pi*(h*a+b*np.sin(h))
def run(level=2,frac=.1,rho=1600.,depth=.5,D=636/G,temp='cold',heat=.001,mix=.1,ground=True,sub=1,days=687):
 if not (0<=frac<=1 and rho>0 and depth>0 and D>0 and temp in ('cold','warm') and heat>=0 and 0<=mix<=.3 and sub>=1 and days<=len(ORBIT['rows'])):raise ValueError('scenario')
 m=geo.Mesh(level,RADIUS)
 with np.load(P.parent/f'Q-53/mesh-{m.n}.npz') as raw:
  if not np.array_equal(m.xyz,raw['xyz']) or not np.array_equal(m.area,raw['meshArea']):raise ValueError('mesh mismatch')
  coeff=raw['coefficientPerExactCellArea'];support=raw['validSupportFraction'];sampled=raw['sampledArea']
 area=m.area;A=area.sum();x=m.xyz[:,2]
 # Common dimensional geometry coefficient across resolutions, not fixed exchange per edge.
 # mix selects K= mix*(planetArea/320)/(86400*sqrt(3)); sqrt(3) ideal equilateral L/d.
 # Distances between actual spherical cell centroids; non-orthogonal mesh is a low-order graph approximation.
 a,b=m.l,m.r
 dist=RADIUS*np.arctan2(np.linalg.norm(np.cross(m.xyz[a],m.xyz[b]),axis=1),np.sum(m.xyz[a]*m.xyz[b],axis=1))
 kappa=mix*(A/320)/(86400*math.sqrt(3))
 exchangeArea=(86400/sub)*kappa*m.length/dist
 maxOutgoingFraction=float(np.max(m.accumulate(exchangeArea,exchangeArea)/area))
 if maxOutgoingFraction>0.95:raise ValueError('passive pair mixing CFL')
 # Water kg/m2 of full target cell, not of only known footprint.
 W0=coeff*rho*depth*frac;W=W0.copy()
 # Heat exchange area uses sampled support ratio (bounded), not assigning unknown physical water.
 Cg=np.maximum(0,(rho*depth*support-W0))*800.
 if np.any(Cg[support>0]<=0):raise ValueError('ground heat capacity')
 T0=(210. if temp=='cold' else 255.)+15*np.sqrt(1-x*x)
 Eg=Cg*T0; E=CP*D*T0+W*th.phase_enthalpy(T0,'ice',PAR)
 initial=float(np.dot(E+Eg,area));stock=float(np.dot(W,area))
 total_in=0.;peakV=peakL=peakMoved=0.;rows=[];maxR=0.;maxMass=0.;gross=0.;unknown0=support==0
 maxEq=0.;maxSat=0.;dt=86400/sub
 def summary(day,T,V,I,L):
  return dict(day=day,vaporKg=float(area@V),iceKg=float(area@I),liquidKg=float(area@L),minTK=float(T.min()),maxTK=float(T.max()),
   redistributedKg=float(area@abs(W-W0)/2),unknownSupportWaterKg=float(area[unknown0]@W[unknown0]))
 T,V,I,L=equilibrium(D,W,E);rows.append(summary(0,T,V,I,L))
 for j,g in enumerate(ORBIT['rows'][:days]):
  Qin=heat*sun(x,g)*support # positive NET supplied external scenario; not actual absorbed/OLR forcing
  for k in range(sub):
   E+=Qin*dt;total_in+=float(area@Qin)*dt
   T,V,I,L=equilibrium(D,W,E)
   if ground and np.any(Cg>0):
    active=Cg>0; Tg=Eg[active]/Cg[active]
    # Q51 compact-ice conductance as conditional effective contact; dry regolith not measured.
    conduct=support[active]*q51.conduct(.5*(Tg+T[active]),np.zeros_like(Tg),1.)/depth
    inv=1/Cg[active]+1/(CP*D)
    dq=(Tg-T[active])/inv*(-np.expm1(-conduct*dt*inv))
    E[active]+=dq;Eg[active]-=dq
    T,V,I,L=equilibrium(D,W,E)
   if mix:
    a,b=m.l,m.r
    # Conditional passive pair mixing by water column gradient, fixed dry air; no wind prediction.
    F=exchangeArea*(V[a]-V[b])
    donor=np.where(F>=0,a,b);rec=np.where(F>=0,b,a);M=abs(F)
    adv=M*th.phase_enthalpy(T[donor],'vapour',PAR)
    W+=(np.bincount(rec,weights=M,minlength=m.n)-np.bincount(donor,weights=M,minlength=m.n))/area
    E+=(np.bincount(rec,weights=adv,minlength=m.n)-np.bincount(donor,weights=adv,minlength=m.n))/area
    gross+=float(np.sum(M))
    T,V,I,L=equilibrium(D,W,E)
   maxR=max(maxR,abs(float(area@(E+Eg))-initial-total_in)/max(abs(initial),1.))
   maxMass=max(maxMass,abs(float(area@W)-stock)/max(stock,1.))
   eq=exact_enthalpy(D,T,V,I,L)
   maxEq=max(maxEq,float(np.max(abs(eq-E))))
   pv=G*(D+V)*RV*V/(DRY_R*D+RV*V)
   sat=np.where(T<=tm,th.psat(np.minimum(T,tm),'ice'),th.psat(np.maximum(T,tm),'liquid'))
   maxSat=max(maxSat,float(np.max(np.maximum(0,pv-sat))))
   if np.any(V<0) or np.any(I<0) or np.any(L<0) or not np.all(np.isfinite(T)):raise ValueError('phase')
   peakV=max(peakV,float(area@V));peakL=max(peakL,float(area@L));peakMoved=max(peakMoved,float(area@abs(W-W0)/2))
  if j%30==29 or j==days-1:rows.append(summary(j+1,T,V,I,L))
 return dict(n=m.n,frac=frac,rho=rho,depth=depth,D=D,temp=temp,heat=heat,mix=mix,ground=ground,sub=sub,days=days,
  stockKg=stock,knownAreaM2=float(sampled@support),initialVaporKg=rows[0]['vaporKg'],peakVaporKg=peakV,peakLiquidKg=peakL,
  peakRedistributedKg=peakMoved,grossMovedVaporKg=gross,energyInputJ=total_in,initialEnergyJ=initial,
  maxRelativeEnergyResidual=maxR,maxRelativeMassResidual=maxMass,maxExactPhaseResidualJm2=maxEq,maxSaturationExcessPa=maxSat,
  diffusionM2s=kappa,maxOutgoingFraction=maxOutgoingFraction,
  spatialFinal=dict(W0=W0.tolist(),support=support.tolist(),W=W.tolist(),T=T.tolist(),V=V.tolist(),I=I.tolist(),L=L.tolist(),E=E.tolist(),Eg=Eg.tolist()) if (days==687 or level==3) else None,
  final=rows[-1],history=rows)
