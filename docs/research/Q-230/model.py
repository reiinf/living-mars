"""Finite conditional mixed ice/aqueous/vapor pore, Q224 HD in source range.

The ice excludes molecular CO2 by assumption; no carbonate/hydrate/ice
inclusion claim. Diagnostic mathematical continuation is NEVER a state
returned by decode. No live model change.
"""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
c=load('q230_q224','Q-224/model.py');q=c.q
RU,RV,VI,VL,PR,TM=c.RU,c.RV,c.VI,c.VL,c.PR,c.TM
MD,MC,MW,CPM=c.MD,c.MC,c.MW,c.CPM
VA,PH=c.VA,c.PH
TMIN=273.15               # HD explicit zero Celsius
DIAG_MIN=273.10            # numerical diagnostic only, never accepted
TRACE=.02
def hdr(t,diagnostic=False):
 if not (DIAG_MIN if diagnostic else TMIN)<=t<=TM:raise ValueError('HD mixed phase outside source temperature support')
 return c.henry(t,'HD',False)
def fixed(t,d,w,V,tag,F,Daq,v,va=VA,ph=PH):
 nt=d/MD;N=tag*nt;ni=nt-N;nC=N-Daq
 I=(1-F)*(w-v);L=F*(w-v)
 if F==0 or Daq==0 and tag==0:
  raise ValueError('use explicit zero-tag/zero-liquid compatibility path')
 if not (0<F<=1 and 0<v<w and 0<=Daq<=N):raise ValueError('invalid fixed mixed partition')
 G=V-I*VI-L*VL-Daq*va
 if G<=0:raise ValueError('finite void exhausted')
 pd=(nt-Daq)*RU*t/G;pv=v*RV*t/G;pC=nC*RU*t/G;pI=ni*RU*t/G;pp=pd+pv
 K,kT=c.henry(t,'HD',False)
 hsol=RU*t*t*kT;deltaU=hsol+RU*t-ph*va;b=Daq/L
 U=d*q.CV*t+v*(q.old.hv(t)-RV*t)+I*(q.old.hc(t,'ice')-PR*VI)+L*(q.old.hc(t,'liquid')-PR*VL)+Daq*deltaU
 sr=CPM*math.log(t/TM)
 gasS=ni*(sr-RU*math.log(pI/PR))+(nC*(sr-RU*math.log(pC/PR)) if nC else 0.)
 aqS=Daq*(sr+RU*math.log(K*PR)+RU*t*kT-RU*(math.log(b)-1)) if Daq else 0.
 S=gasS+aqS+v*q.s_v(t,pv)+I*q.s_c(t,'ice')+L*q.s_c(t,'liquid')-c.mixing0(nt,N)
 mu_i=RV*t*(math.log(pv)-q.log_sat(t,'ice'))-(pp-PR)*VI
 mu_l=RV*t*(math.log(pv)-q.log_sat(t,'liquid'))-(pp-PR)*VL+RU*t*b
 mu_carbon=math.log(b/K/pC)+(pp-ph)*va/(RU*t) if Daq and pC else None
 return dict(T=t,v=v,i=I,l=L,void=G,pd=pd,pv=pv,P=pp,U=U,S=S,F=U-t*S,xv=pv/pp,
  N=N,D=Daq,gasC=nC,gasInert=ni,carbonMassTotal=N*MC,backgroundMass=d-N*MC,dryGasMass=d-Daq*MC,
  carbonGasMass=nC*MC,carbonAqMass=Daq*MC,pC=pC,pI=pI,molality=b,aWater=math.exp(-MW*b),
  f=tag,liquidFraction=F,law='HD',Va=va,PH=ph,H=K,dHsol=hsol,dissolvedDeltaU=Daq*deltaU,
  gaugeMixingConstant=c.mixing0(nt,N),mode='finite mixed molecular HD',muIceResidual=mu_i,
  muLiquidResidual=mu_l,muCarbonNormalized=mu_carbon,
  iceToLiquidChemicalDifference=q.phase_delta(t,pp)-RU*t*b)
def incipient(t,d,w,V,tag,va=VA,ph=PH,diagnostic=False):
 K,_=hdr(t,diagnostic)
 a=q.at(t,d,w,V,0.)
 if a['i']<=0:raise ValueError('no condensed ice for incipient liquid')
 z=c.tagged_base(a,d,w,V,tag,va,ph,'HD')
 b=K*z['pC']*math.exp(-(a['P']-ph)*va/(RU*t))
 z.update(liquidFraction=0.,incipientMolality=b,iceToLiquidChemicalDifference=q.phase_delta(t,a['P'])-RU*t*b,
          mode='incipient pure ice with virtual liquid affinity')
 if b>TRACE or a['P']>q.MAXP:raise ValueError('virtual liquid beyond trace support')
 return z
def at(t,d,w,V,tag,F,va=VA,ph=PH,diagnostic=False):
 """Constrained fraction; not an equilibrium across I/L until mu_i=mu_l."""
 K,_=hdr(t,diagnostic);nt,N,ni,mi=c.stocks(d,w,V,tag,va)
 if not 0<tag or not 0<=F<=1 or not 0<=ph<=101325.:raise ValueError('constrained mixed controls')
 if w<=0 or N/w>.019:raise ValueError('trace total carbon/water envelope')
 if F==0:return incipient(t,d,w,V,tag,va,ph,diagnostic)
 iv=(1-F)*VI+F*VL;ls=(1-F)*q.log_sat(t,'ice')+F*q.log_sat(t,'liquid')
 def solve_v(a):
  def res(v):
   wc=w-v;L=F*wc;G=V-wc*iv-a*va
   if G<=0:raise ValueError('no gas void')
   pp=((nt-a)*RU+v*RV)*t/G
   return math.log(v*RV*t/G)-ls-(pp-PR)*iv/(RV*t)+MW*F*a/L if v else -math.inf
  end=np.nextafter(w,0.)
  if res(end)<=0:raise ValueError('drying unsupported')
  return brentq(res,0.,end,rtol=9e-16,xtol=5e-324,maxiter=180)
 def candidate(a):return fixed(t,d,w,V,tag,F,a,solve_v(a),va,ph)
 def f(a):
  s=candidate(a)
  return a-K*s['l']*s['pC']*math.exp(-(s['P']-ph)*va/(RU*t))
 # Limit trial solute to finite inventory and at most nominal trace mass.
 upper=min(N,TRACE*F*w)
 if f(upper)<0:raise ValueError('trace dissolved root outside bracket')
 a=brentq(f,0.,upper,rtol=9e-16,xtol=5e-324,maxiter=160)
 s=candidate(a)
 if s['P']>q.MAXP or s['molality']>TRACE or s['i']<0 or s['l']<=0:raise ValueError('mixed finite closure guard')
 if abs(s['muCarbonNormalized'])>1e-10:raise ArithmeticError('carbon equilibrium residual')
 # Weighted water condition for a constrained phase fraction.
 if abs((1-F)*s['muIceResidual']+F*s['muLiquidResidual'])>1e-6:raise ArithmeticError('weighted water affinity')
 return s
def coexist(d,w,V,tag,F,va=VA,ph=PH,diagnostic=False):
 lo=DIAG_MIN if diagnostic else TMIN
 a=at(lo,d,w,V,tag,F,va,ph,diagnostic)
 if a['iceToLiquidChemicalDifference']<-1e-8:raise ValueError('coexistence below HD lower temperature; no accepted mixed state')
 b=at(TM,d,w,V,tag,F,va,ph,diagnostic)
 if b['iceToLiquidChemicalDifference']>1e-8:raise ValueError('coexistence beyond declared triple bracket')
 t=lo if abs(a['iceToLiquidChemicalDifference'])<=1e-8 else (
  TM if abs(b['iceToLiquidChemicalDifference'])<=1e-8 else brentq(lambda T:at(T,d,w,V,tag,F,va,ph,diagnostic)['iceToLiquidChemicalDifference'],lo,TM,xtol=1e-12,rtol=9e-16))
 s=at(t,d,w,V,tag,F,va,ph,diagnostic)
 if abs(s['iceToLiquidChemicalDifference'])>5e-7:raise ArithmeticError('I/L chemical equilibrium')
 if F>0 and max(abs(s['muIceResidual']),abs(s['muLiquidResidual']))>1e-6:raise ArithmeticError('mixed water affinity')
 s['scope']='analytic diagnostic only; not a state returned by decode' if diagnostic else 'HD conditional finite equilibrium, accepted T range'
 s['belowSourceT']=bool(t<TMIN)
 return s
def fraction_domain(d,w,V,tag,va=VA,ph=PH):
 # At the strict lower endpoint, determine minimum supported liquid
 # fraction for this exact closed stock. Monotonicity is checked on a
 # deterministic mesh; do not assume arbitrary geometry if it fails.
 fs=np.linspace(0,1,17);a=[at(TMIN,d,w,V,tag,float(f),va,ph)['iceToLiquidChemicalDifference']for f in fs]
 if np.min(np.diff(a))<-1e-7:raise ValueError('nonmonotone mixed support; no fraction inversion')
 if a[-1]<-1e-8:return None
 f0=0. if a[0]>=-1e-8 else brentq(lambda F:at(TMIN,d,w,V,tag,F,va,ph)['iceToLiquidChemicalDifference'],0.,1.,xtol=1e-13)
 return f0,1.
def cold_if_proven(y,V,tag,law,va,ph):
 d,w,E=map(float,y)
 try:s=q.decode(y,V)
 except ValueError:return None
 if s['l']!=0 or s['i']<=0 or not 196.<=s['T']<=TM:return None
 t=s['T']
 # Q224 retained exactly at T<=273K via its own decode. In the gap below
 # measured HD, use only a sufficient stability bound *for all allowed
 # trace concentrations*, not a guessed Henry coefficient.
 pureDelta=q.phase_delta(t,s['P'])
 if pureDelta-RU*t*TRACE>=0:
  z=c.tagged_base(s,d,w,V,tag,va,ph,law)
  z.update(liquidFraction=0.,mode='pure ice stable against every admitted trace liquid',traceStabilityMargin=pureDelta-RU*t*TRACE)
  return z
 if law=='HD' and t>=TMIN:
  z=incipient(t,d,w,V,tag,va,ph)
  if z['iceToLiquidChemicalDifference']>=-1e-8:return z
 return None
def decode(y,V,tag,law='HD',va=VA,ph=PH):
 d,w,E=map(float,y)
 if law not in c.LIMITS or not math.isfinite(E) or not math.isfinite(ph) or not 0<=ph<=101325.:raise ValueError('invalid law/energy/reference')
 # Preserve Q224 cold, zero tag, and accepted warm states bit-for-bit.
 try:return c.decode(y,V,tag,law,va,ph)
 except ValueError as ex:old_reason=str(ex)
 nt,N,ni,mi=c.stocks(d,w,V,tag,va)
 if N==0:raise ValueError(old_reason)
 s=cold_if_proven(y,V,tag,law,va,ph)
 if s is not None:return s
 if law!='HD':raise ValueError('Zheng has no measured near-triple support; no new mixed phase')
 dom=fraction_domain(d,w,V,tag,va,ph)
 if dom is not None:
  f0,_=dom;aa=coexist(d,w,V,tag,f0,va,ph);bb=coexist(d,w,V,tag,1.,va,ph)
  if aa['U']<=E<=bb['U']:
   if f0==1. and E==bb['U']:return bb
   # U strictly increasing with F over supported mesh. Verify before root.
   FF=np.linspace(f0,1.,5);UU=np.array([coexist(d,w,V,tag,float(f),va,ph)['U']for f in FF])
   if np.any(np.diff(UU)<=0):raise ValueError('nonmonotone mixed U branch')
   F=f0 if E==aa['U'] else 1. if E==bb['U'] else brentq(lambda F:coexist(d,w,V,tag,F,va,ph)['U']-E,f0,1.,xtol=1e-13)
   z=coexist(d,w,V,tag,F,va,ph)
   if abs(z['U']-E)>2e-10*max(1.,abs(E)):raise ArithmeticError('mixed U residual')
   return z
  lower=bb
 else:lower=at(TMIN,d,w,V,tag,1.,va,ph)
 upper=at(TM,d,w,V,tag,1.,va,ph)
 if lower['U']<=E<=upper['U']:
  t=brentq(lambda t:at(t,d,w,V,tag,1.,va,ph)['U']-E,lower['T'],TM,xtol=1e-12)
  z=at(t,d,w,V,tag,1.,va,ph)
  if z['iceToLiquidChemicalDifference']>1e-7:raise ValueError('ice stable; liquid-only solution rejected')
  if abs(z['U']-E)>2e-10*max(1.,abs(E)):raise ArithmeticError('liquid U residual')
  return z
 raise ValueError('gap or unsupported phase outside measured Henry T; no state returned')
def phase(y,V,tag,law='HD',va=VA,ph=PH):
 s=decode(y,V,tag,law,va,ph)
 return np.array([s[k]for k in ('T','v','i','l','void','pd','pv','D','gasC','pC','pI')])
