"""Finite conditional molecular-CO2 partition in a closed Q218 pore.

No actual carbon tag is present in Q218; caller explicitly supplies a
counterfactual fraction of its fixed dry mole inventory. No pH, alkalinity,
ions, ice-carbon equilibrium or kinetics. Warm pure-water Henry support only.
"""
from pathlib import Path
import math,sys,importlib.util,csv
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parent;D=P.parent
def load(name,path):
 s=importlib.util.spec_from_file_location(name,D/path);x=importlib.util.module_from_spec(s);sys.modules[name]=x;s.loader.exec_module(x);return x
q=load('q224_q218','Q-218/model.py')
RU=8.31446261815324;R,RV,VI,VL,PR,TM=q.R,q.RV,q.VI,q.VL,q.PR,q.TM
MD=RU/R;MC=.0440095;MW=RU/RV
CPM=q.CP*MD;CVM=CPM-RU
# NIST/Harvey et al. 2005 Table IV; no T dependence asserted.
VA=34.2e-6;PH=101325.
# Q32/Q82 pure water branch, not new calibration.
HD=(2385.73,14.0184,.0152642)
zr=[tuple(map(float,r))for r in list(csv.reader((D/'Q-82/low-pressure-carbon/zheng-table3.csv').open()))[1:] if float(r[0])==0]
def znode(T):
 a=[r for r in zr if r[1]==T];return math.exp(sum(math.log(r[4])for r in a)/len(a))
Z0,Z1=znode(278.15),znode(308.08)
B=(math.log(Z1)-math.log(Z0))/(1/308.08-1/278.15)
LIMITS={'HD':(TM,310.),'Zheng':(278.19,308.08)}
def henry(t,law,strict=True):
 lo,hi=LIMITS[law]
 if strict and not lo<=t<=hi:raise ValueError('outside declared warm Henry range')
 if law=='HD':
  a,b,c=HD;lk=math.log(10)*(a/t-b+c*t)-math.log(101325.)
  d=math.log(10)*(-a/t**2+c)
 else:
  lk=-math.log(.01801528*1e6*Z0)-B*(1/t-1/278.15)
  d=B/t**2
 return math.exp(lk),d
def stocks(d,w,V,f,va):
 q.check_stock(d,w,V)
 if not math.isfinite(f) or not 0<=f<min(1.,MD/MC):raise ValueError('finite dry-tag mass invalid')
 if not math.isfinite(va) or not 32.2e-6<=va<=36.2e-6:raise ValueError('partial molar volume outside declared sensitivity')
 nt=d/MD;N=nt*f;ni=nt-N;mi=d-N*MC
 if mi<=0:raise ValueError('nonpositive residual dry component')
 # Stronger entire-domain pressure envelope including dissolved volume.
 if V-w*VI-N*va<=0 or d*R*310/(V-w*VI-N*va)+6500>q.MAXP:raise ValueError('rigid volume envelope with dissolved stock')
 return nt,N,ni,mi
def mixing0(nt,N):
 ni=nt-N
 return -RU*(N*math.log(N/nt)+ni*math.log(ni/nt)) if N else 0.
def tagged_base(s,d,w,V,f,va,ph,law):
 nt,N,ni,mi=stocks(d,w,V,f,va)
 z=dict(s)
 z.update(N=N,D=0.,gasC=N,gasInert=ni,carbonMassTotal=N*MC,backgroundMass=mi,dryGasMass=d,
  carbonGasMass=N*MC,carbonAqMass=0.,pC=f*s['pd'],pI=(1-f)*s['pd'],molality=0.,aWater=1.,
  f=f,law=law,Va=va,PH=ph,dissolvedDeltaU=0.,gaugeMixingConstant=mixing0(nt,N),mode='Q218 exact no dissolved phase')
 return z
def partition(t,d,w,V,f,va,pH,law,Daq,v):
 """Fixed warm liquid-vapor composition (also off-equilibrium test state)."""
 nt=d/MD;N=nt*f;ni=nt-N;nC=N-Daq;L=w-v
 if not (0<=Daq<=N and v>0 and L>0):raise ValueError('invalid fixed partition')
 G=V-L*VL-Daq*va
 if G<=0:raise ValueError('no gas void')
 pC=nC*RU*t/G;pI=ni*RU*t/G;pv=v*RV*t/G;pd=pI+pC;pp=pd+pv
 K,kT=henry(t,law,False);hsol=RU*t*t*kT
 b=Daq/L;aw=math.exp(-MW*b)
 # All dry moles carry the same inherited aggregate sensible gauge before
 # labeling. Transfer changes U by DeltaH_sol+RT-PH*Va, independent of
 # selected individual gas heat capacities. No invented measured Cp.
 dU=hsol+RU*t-pH*va
 U=d*q.CV*t+v*(q.old.hv(t)-RV*t)+L*(q.old.hc(t,'liquid')-PR*VL)+Daq*dU
 # Normalize entropy by constant ideal mixing for original all-gas tag,
 # so D=0 reproduces the Q218 entropy exactly within rounding.
 sref=CPM*math.log(t/TM)
 gasS=ni*(sref-RU*math.log(pI/PR))+(nC*(sref-RU*math.log(pC/PR)) if nC else 0.)
 aqS=Daq*(sref+RU*math.log(K*PR)+RU*t*kT-RU*(math.log(b)-1)) if Daq else 0.
 S=gasS+aqS+v*q.s_v(t,pv)+L*q.s_c(t,'liquid')-mixing0(nt,N)
 return dict(T=t,v=v,i=0.,l=L,void=G,pd=pd,pv=pv,P=pp,U=U,S=S,F=U-t*S,xv=pv/pp,
  N=N,D=Daq,gasC=nC,gasInert=ni,carbonMassTotal=N*MC,backgroundMass=d-N*MC,dryGasMass=d-Daq*MC,
  carbonGasMass=nC*MC,carbonAqMass=Daq*MC,pC=pC,pI=pI,molality=b,aWater=aw,
  f=f,law=law,Va=va,PH=pH,H=K,dHsol=hsol,dissolvedDeltaU=Daq*dU,gaugeMixingConstant=mixing0(nt,N),mode='finite warm molecular Henry')
def solve_v(t,d,w,V,f,va,ph,law,aq):
 nt=d/MD;N=nt*f
 def residual(v):
  L=w-v;G=V-L*VL-aq*va;pv=v*RV*t/G;pp=((nt-aq)*RU+v*RV)*t/G
  return math.log(pv)-q.log_sat(t,'liquid')-(pp-PR)*VL/(RV*t)+MW*aq/L if v else -math.inf
 end=np.nextafter(w,0.)
 if end<=0 or residual(end)<=0:raise ValueError('drying/gas-only warm liquid branch unsupported')
 return brentq(residual,0.,end,rtol=9e-16,xtol=5e-324,maxiter=180)
def warm(t,d,w,V,f,law='HD',va=VA,ph=PH):
 if law not in LIMITS or not LIMITS[law][0]<=t<=LIMITS[law][1]:raise ValueError('warm Henry support')
 if not math.isfinite(ph) or not 0<=ph<=101325.:raise ValueError('Henry pressure reference sensitivity')
 nt,N,ni,mi=stocks(d,w,V,f,va)
 if N==0:return tagged_base(q.at_equil(t,d,w,V),d,w,V,f,va,ph,law)
 if w<=0 or N/w>.019:raise ValueError('outside declared trace solvent envelope')
 def at(a):
  v=solve_v(t,d,w,V,f,va,ph,law,a)
  return partition(t,d,w,V,f,va,ph,law,a,v)
 K,_=henry(t,law)
 def residual(a):
  s=at(a)
  return a-K*s['l']*s['pC']*math.exp(-(s['P']-ph)*va/(RU*t))
 aq=brentq(residual,0.,N,xtol=5e-324,rtol=9e-16,maxiter=100)
 s=at(aq)
 if s['P']>q.MAXP or s['molality']>.02 or s['l']<=0:raise ValueError('outside trace molecular Henry closure')
 if s['T']<=TM+.02 and q.phase_delta(t,s['P'])-RU*t*s['molality']>0:raise ValueError('ice/solution mixed phase unsupported')
 if abs(residual(aq))>1e-12*max(N,1e-20):raise ArithmeticError('carbon residual')
 return s
def decode(y,V,f,law='HD',va=VA,ph=PH):
 d,w,U=map(float,y)
 if law not in LIMITS or not math.isfinite(ph) or not 0<=ph<=101325. or not math.isfinite(U):raise ValueError('invalid law/energy/reference')
 nt,N,ni,mi=stocks(d,w,V,f,va)
 if N==0:return tagged_base(q.decode(y,V),d,w,V,f,va,ph,law)
 try:s=q.decode(y,V)
 except ValueError:s=None
 # Cold exact branch only where CO2 remains gas at P<=50kPa. No ice-carbon
 # partition or extrapolated Henry through partially melted states.
 if s is not None and not s['l'] and s['T']>=196. and (s['T']<=273.0 or w==0):
  return tagged_base(s,d,w,V,f,va,ph,law)
 if s is not None and s['T']<196.:raise ValueError('cold CO2 phase unsupported below 196K')
 lo,hi=LIMITS[law]
 a=warm(lo,d,w,V,f,law,va,ph);b=warm(hi,d,w,V,f,law,va,ph)
 if U<a['U'] or U>b['U']:raise ValueError('outside supported all-liquid Henry energy interval; no mixed-phase extrapolation')
 t=brentq(lambda T:warm(T,d,w,V,f,law,va,ph)['U']-U,lo,hi,xtol=1e-11)
 z=warm(t,d,w,V,f,law,va,ph)
 if abs(z['U']-U)>1e-10*max(1.,abs(U)):raise ArithmeticError('finite U residual')
 return z
def phase(y,V,f,law='HD',va=VA,ph=PH):
 s=decode(y,V,f,law,va,ph)
 return np.array([s[k]for k in ('T','v','i','l','void','pd','pv','D','gasC','pC','pI')])
