"""Near-triple Henry-source sensitivity; NO replacement of Q230 decode."""
import importlib.util,sys,math,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,root
P=Path(__file__).resolve().parent;D=P.parent
s=importlib.util.spec_from_file_location('q236_q230',D/'Q-230/model.py');m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m)
q=m.q;c=m.c
R,Rv,VI,VL,PR,TM,VA,PH=m.RU,m.RV,m.VI,m.VL,m.PR,m.TM,m.VA,m.PH
T0=273.15
def stock():
 j=json.load(open(D/'Q-224/results.json'))
 return tuple(j['stock'][k] for k in ('dry','water','V','U'))
def hd(T):return c.henry(T,'HD',False)
def ds(T,p=PH/1e5):
 # Duan & Sun (2003) Table 2, pure-water standard potential; pressure bar.
 a,b,cc,e,f,g,h,i,j,k=28.9447706,-.0354581768,-4770.67077,1.02782768e-5,33.8126098,.00904037140,-.00114934031,-.307405726,-.0907301486,.000932713393
 z=630-T
 par=a+b*T+cc/T+e*T*T+f/z+g*p+h*p*math.log(T)+i*p/T+j*p/z+k*p*p/z**2
 der=b-cc/T**2+2*e*T+f/z**2+h*p/T-i*p/T**2+j*p/z**2+2*k*p*p/z**3
 return math.exp(-par)/1e5,-der
def carroll(T):
 a,b,c0,e=-6.8346,12817.,-3.7668e6,2.997e8
 lnH=a+b/T+c0/T**2+e/T**3
 # Henry coefficient on mole fraction, converted in infinite-dilution limit.
 return math.exp(-lnH)/(.01801528*1e6),b/T**2+2*c0/T**3+3*e/T**4
def carroll_ref(T):
 # convert pure solvent saturation-pressure reference to Q224 PH,
 # retaining the Q224 conditional aqueous partial molar volume.
 K,k=carroll(T);ps=math.exp(q.log_sat(T,'liquid'))
 shift=-(PH-ps)*VA/(R*T)
 # finite derivative cross-check in verifier; analytic saturation derivative
 dsat=(math.exp(q.log_sat(T+1e-4,'liquid'))-math.exp(q.log_sat(T-1e-4,'liquid')))/2e-4
 return K*math.exp(shift),k+VA/R*(dsat/T+(PH-ps)/T**2)
LAWS={'HD':hd,'DS03':ds,'Carroll91':carroll_ref}
def threshold(T,d,w,V,tag,F):
 """At specified T,F, solve phase chemical potentials without Henry.
 Kcrit is reconstructed only after gas/solute equilibrium threshold is known.
 """
 nt=d/m.MD;N=tag*nt
 if F==0:
  a=q.at(T,d,w,V,0.);pp=a['P'];pc=tag*a['pd'];b=q.phase_delta(T,pp)/(R*T)
  return dict(Kcrit=b/pc*math.exp((pp-PH)*VA/(R*T)),b=b,pC=pc,P=pp,D=0.,v=a['v'])
 def state(v,A):
  G=V-(w-v)*((1-F)*VI+F*VL)-A*VA
  pv=v*Rv*T/G;pc=(N-A)*R*T/G;pp=((nt-A)*R*T+v*Rv*T)/G
  return G,pv,pc,pp
 def vapor(A):
  def res(v):
   G,pv,pc,pp=state(v,A)
   return math.log(pv)-q.log_sat(T,'ice')-(pp-PR)*VI/(Rv*T)
  return brentq(res,1e-20,w-1e-12,xtol=5e-324,rtol=9e-16)
 def aff(A):
  v=vapor(A);G,pv,pc,pp=state(v,A)
  return q.phase_delta(T,pp)-R*T*A/(F*(w-v))
 if aff(0.)<=0:raise ValueError('no positive finite threshold')
 if aff(N)>=0:return dict(Kcrit=None,b=None,pC=0.,P=state(vapor(N),N)[3],D=N,v=vapor(N),reason='even entire carbon inventory insufficient')
 A=brentq(aff,0.,N,xtol=5e-324,rtol=9e-16);v=vapor(A);G,pv,pc,pp=state(v,A);b=A/(F*(w-v))
 return dict(Kcrit=b/pc*math.exp((pp-PH)*VA/(R*T)),b=b,pC=pc,P=pp,D=A,v=v,void=G)
def generic(T,d,w,V,tag,F,law):
 """Conditional constrained state with consistent U,S standard-state change."""
 K,k=law(T);K0,k0=hd(T);nt=d/m.MD;N=tag*nt
 if F==0:
  z=m.incipient(T,d,w,V,tag,diagnostic=True)
  b=K*z['pC']*math.exp(-(z['P']-PH)*VA/(R*T))
  z.update(incipientMolality=b,iceToLiquidChemicalDifference=q.phase_delta(T,z['P'])-R*T*b,H=K)
  return z
 iv=(1-F)*VI+F*VL;ls=(1-F)*q.log_sat(T,'ice')+F*q.log_sat(T,'liquid')
 def vsolve(A):
  def r(v):
   G=V-(w-v)*iv-A*VA;pp=((nt-A)*R+v*Rv)*T/G
   return math.log(v*Rv*T/G)-ls-(pp-PR)*iv/(Rv*T)+m.MW*A/(w-v)
  return brentq(r,1e-20,w-1e-12,xtol=5e-324,rtol=9e-16)
 def cand(A):return m.fixed(T,d,w,V,tag,F,A,vsolve(A))
 def res(A):
  z=cand(A);return A-K*z['l']*z['pC']*math.exp(-(z['P']-PH)*VA/(R*T))
 A=brentq(res,0.,min(N,m.TRACE*F*w),xtol=5e-324,rtol=9e-16);z=cand(A)
 z['U']+=A*R*T*T*(k-k0);z['S']+=A*R*(math.log(K/K0)+T*(k-k0));z['F']=z['U']-T*z['S']
 z.update(H=K,dHsol=R*T*T*k,muCarbonNormalized=math.log(z['molality']/K/z['pC'])+(z['P']-PH)*VA/(R*T),
          dissolvedDeltaU=A*(R*T*T*k+R*T-PH*VA))
 return z
def coexist(d,w,V,tag,F,law):
 T=brentq(lambda T:generic(T,d,w,V,tag,F,law)['iceToLiquidChemicalDifference'],273.10,TM,xtol=1e-12)
 z=generic(T,d,w,V,tag,F,law)
 return z
def morgan():
 out=[]
 for p,s in zip([5.70,16.,32.27,53.02,68.13,85.30],[.0202,.0661,.1412,.2143,.2929,.3676]):
  pc=p*1333.22387415;b=1000*s/(100-s)/44.0095
  pp=pc+math.exp(q.log_sat(T0,'liquid'))
  out.append(dict(cmHg=p,massPercent=s,pC=pc,b=b,apparentK=b/pc,conditionalKref=b/pc*math.exp((pp-PH)*VA/(R*T0))))
 return out
# Strict physical decoder intentionally delegates without fallback.
strict_decode=m.decode
