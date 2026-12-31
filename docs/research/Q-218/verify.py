"""Independent pressure-coordinate equilibrium, finite entropy and energy audits."""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.optimize import brentq
import mpmath as mp
import model as m
P=m.P;D=m.D;sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
PR=611.657;TM=273.16;R=m.R;RV=461.5;CP=735.;CPV=1871.5;OFF=2758805.814468
CV=CP-R;CVV=CPV-RV;VI=1/917.;VL=1/1000.
counts={};worst={}
def check(label,test):
 counts[label]=counts.get(label,0)+1
 if not test:raise AssertionError(label)
def bound(label,residual,limit):
 residual=abs(float(residual));worst[label]=max(worst.get(label,0.),residual)
 if residual>limit:raise AssertionError((label,residual,limit))
 counts[label]=counts.get(label,0)+1
# Independent expressions: log saturation plus analytic derivative from
# source, separately use arbitrary precision differentiating the function.
def li(T):return 9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T
def ll0(T):return 54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T)
SHIFT=li(TM)-ll0(TM)
def ll(T):return ll0(T)+SHIFT
def deriv(T,k):
 if k==0:return 5723.265/T**2+3.53068/T-.00728332
 q=.0415*(T-218.8);a=53.878-1331.22/T-9.44523*math.log(T)+.014025*T
 return 6763.22/T**2-4.210/T+.000367+.0415*a/(math.cosh(q)**2)+math.tanh(q)*(1331.22/T**2-9.44523/T+.014025)
def ucond(T,k):return CPV*T+OFF-RV*T*T*deriv(T,k)-PR*(VI if k==0 else VL)
def entropy_cond(T,k):return CPV*math.log(T/TM)-RV*((li if k==0 else ll)(T)-math.log(PR))-RV*T*deriv(T,k)
# Independent pressure-coordinate stock relation; no model phase at() used.
def vp_root(T,d,w,V,f):
 b=VI+(VL-VI)*f;vmin=V-w*b
 gas_pressure=w*RV*T/V
 if not w:return 0.
 def Pv(v):return v*RV*T/(vmin+b*v)
 def m_from_pressure(p):return p*vmin/(RV*T-p*b)
 def drag(logpv):
  pp=math.exp(logpv)
  va=m_from_pressure(pp);vg=vmin+b*va
  total=pp+d*R*T/vg
  return logpv-((1-f)*li(T)+f*ll(T))-(total-PR)*b/(RV*T)
 lp=math.log(gas_pressure)
 if drag(lp)<=0:return w
 lo=lp-1000.
 # exp(very negative) underflow is harmless here.
 lp=brentq(drag,lo,lp,xtol=1e-12)
 return m_from_pressure(math.exp(lp))
def partition(T,d,w,V,va,f):
 i=(w-va)*(1-f);l=(w-va)*f;G=V-i*VI-l*VL
 pv=va*RV*T/G;pd=d*R*T/G
 U=d*CV*T+va*(CVV*T+OFF)+i*ucond(T,0)+l*ucond(T,1)
 S=d*(CP*math.log(T/TM)-R*math.log(pd/PR))
 if va:S+=va*(CPV*math.log(T/TM)-RV*math.log(pv/PR))
 S+=i*entropy_cond(T,0)+l*entropy_cond(T,1)
 return np.array([U,S,G,pd,pv,i,l])
def compare_state(s,d,w,V,E):
 T=s['T'];va=s['v'];f=s['l']/(s['i']+s['l']) if s['i']+s['l'] else 0.
 p=partition(T,d,w,V,va,f)
 for n,(x,y) in enumerate(zip(p,[s[k] for k in ('U','S','void','pd','pv','i','l')])):
  bound('direct independent partition '+str(n),(x-y)/max(abs(y),1e-20),3e-9)
 bound('energy', (p[0]-E)/max(1.,abs(E)),1e-10)
 bound('water', (s['v']+s['i']+s['l']-w)/max(w,1e-20),3e-15)
 bound('rigid volume',(s['void']+s['i']*VI+s['l']*VL-V)/V,2e-15)
 if va:
  # Pressure-domain oracle for vapor saturation at actual condensed f
  v0=vp_root(T,d,w,V,f)
  # If all gas and warm, use stable liquid not hypothetical ice.
  if va==w and T>TM+.02:v0=vp_root(T,d,w,V,1)
  bound('independent pressure root',(v0-va)/max(va,1e-25),5e-10)
 check('within supported envelope',m.LO<=T<=m.HI and s['P']<=m.MAXP)
 if s['i'] and s['l']:
  # Both chemical potentials agree in a finite-pressure condensed mixture.
  bound('ice-liquid chemical residual',RV*T*(ll(T)-li(T))+(p[3]+p[4]-PR)*(VL-VI),8e-7)
 return f
def entropy_search(s,d,w,V,E,rng,N=25):
 T=s['T'];va0=s['v'];f0=s['l']/(s['i']+s['l']) if s['i']+s['l'] else 0.
 for j in range(N):
  if j%5==0:va=w*float(rng.random())
  elif j%5==1:va=min(w,va0*math.exp(float(rng.uniform(-6.,6.))))
  else:va=min(w,va0*float(rng.uniform(.9,1.1)))
  if abs(T-TM)<.1:f=float(rng.random()) if j%3 else f0
  else:f=0. if T<TM else 1.
  def part(t):return partition(t,d,w,V,va,f)
  low=max(m.LO,236.)if f>0 else m.LO
  high=min(m.HI,TM+.02) if f<1 else m.HI
  if low>=high or E<part(low)[0] or E>part(high)[0]:continue
  t=brentq(lambda t:part(t)[0]-E,low,high,xtol=1e-11)
  z=part(t);check('finite entropy competitor admissible',all(np.isfinite(z)))
  # numerical error absolute depends on entropy gauge and E root; scale.
  bound('competitor energy',(z[0]-E)/max(1.,abs(E)),2e-10)
  excess=z[1]-s['S'];worst['max entropy competitor excess']=max(worst.get('max entropy competitor excess',0.),excess)
  check('entropy maximum sampled',excess<2e-9*max(1.,abs(s['S'])))
def thermodynamic_diff(s,d,w,V):
 # Independent off-equilibrium potential derivatives at fixed phase masses.
 # Exclude exact-zero species in the log evaluation, never invent trace mass.
 T=s['T'];f=s['l']/(s['i']+s['l']) if s['i']+s['l'] else 0.
 va=s['v']
 def free(t,vv):
  q=partition(t,d,w,vv,va,f);return q[0]-t*q[1]
 hT=1e-3;hV=V*1e-5
 sd=-(free(T+hT,V)-free(T-hT,V))/(2*hT)
 pd=-(free(T,V+hV)-free(T,V-hV))/(2*hV)
 bound('dF/dT=-S',(sd-s['S'])/max(abs(s['S']),1e-3),2e-7)
 # For condensed huge E vs tiny compressed V derivative cancellation can
 # dominate; use relative or low absolute floor.
 bound('dF/dV=-P',(pd-s['P'])/max(abs(s['P']),1.),5e-5)
def mp_checks():
 mp.mp.dps=45
 a=lambda T:mp.mpf('9.550426')-mp.mpf('5723.265')/T+mp.mpf('3.53068')*mp.log(T)-mp.mpf('.00728332')*T
 b=lambda T:mp.mpf('54.842763')-mp.mpf('6763.22')/T-mp.mpf('4.210')*mp.log(T)+mp.mpf('.000367')*T+mp.tanh(mp.mpf('.0415')*(T-mp.mpf('218.8')))*(mp.mpf('53.878')-mp.mpf('1331.22')/T-mp.mpf('9.44523')*mp.log(T)+mp.mpf('.014025')*T)
 for T in (155,180,215,250,270,273.16,280,300,310):
  for k,fun in enumerate((a,b)):
   x=mp.mpf(str(T));der=mp.diff(fun,x)
   bound('mp independent caloric derivative',(der-deriv(T,k))/der,8e-15)
   # Check latent definition against arbitrary precision derivative.
   bound('mp independent latent',(m.latent(T,'ice'if k==0 else 'liquid')-RV*x*x*der)/(RV*x*x*der),5e-14)
def main():
 j=json.loads((P/'results.json').read_text());d=j['stock']['dry'];w=j['stock']['water'];V=j['stock']['V'];U=j['stock']['U'];rng=np.random.default_rng(218)
 for k,v in j['sources'].items():check('source SHA',sha(D/k)==v)
 for row in j['archiveColdParity']:
  a=np.load(D/row['file']);check('cold SHA',sha(D/row['file'])==row['sha']);archive=a['steps_phase' if 'steps_phase' in a else 'steps_pore']
  for y,b in zip(a['steps_y'],archive):
   orig=y.copy();old=m.phase_compat(y,V);check('legacy exact cold archived',np.array_equal(old,b));s=m.decode(y,V);check('unchanged input',np.array_equal(y,orig));compare_state(s,d,w,V,y[2])
   bound('cold |Tnew-Tlegacy| K',s['T']-b[0],5e-9)
 for c in j['calorimetryControls']:
  s=c['state'];E=c['heatFromActualOpeningJm2']+U;z=m.decode([d,w,E],V)
  compare_state(z,d,w,V,E);f=compare_state(s,d,w,V,E)
  for k in ('T','v','i','l','U','S','P'):bound('record re-eval '+k,(z[k]-s[k])/max(1e-20,abs(s[k])),1e-8)
  if c['kind']=='temperature':bound('controlled inverse temperature',s['T']-c['requestT'],2e-8)
  else:
   bound('controlled inverse fraction',f-c['requestedLiquidFraction'],2e-12)
   # Eq.(1) independently evaluated using high precision to avoid
   # cancellation (this is only near-triple ice-Ih, no high-P extrapolation).
   mp.mp.dps=35
   def p_iapws(t):
    theta=mp.mpf(str(t))/mp.mpf('273.16')
    return mp.mpf('611.657')*(1+sum(mp.mpf(a)*(1-theta**mp.mpf(b))for a,b in [('1195393.37','3'),('80818.3159','25.75'),('3338.26860','103.75')]))
   ref=brentq(lambda t:float(p_iapws(t))-s['P'],273.14,273.16,xtol=1e-12)
   bound('IAPWS independent T check',ref-c['IAPWSNearTripleT'],2e-11)
   bound('IAPWS near triple T difference',s['T']-ref,2e-6)
  if s['xv']>.02:check('old path rejects non-dilute',c['legacy'] is None)
  entropy_search(s,d,w,V,E,rng,35);thermodynamic_diff(s,d,w,V)
 # Random conditional ideal binary states, broad water loading, dry partial
 # pressures, gas-only, ice-only, liquid-only, and phase mixtures.
 cases={}
 for i in range(220):
  V=float(10**rng.uniform(-4,-1));w=float(V*917*10**rng.uniform(-11,-.05)) if i%4 else 0.
  d=float(rng.uniform(1000,40000)*(V-w/917)/(R*310))
  T=float(rng.uniform(156.,309.))
  if i%4==0:T=float(rng.uniform(275,309));w=0.
  if i%4==1:w=float(V*917*rng.uniform(.1,.8));d=float(rng.uniform(1000,40000)*(V-w/917)/(R*310));s=m.melt(d,w,V,float(rng.uniform(.01,.99)))
  else:s=m.at_equil(T,d,w,V)
  E=s['U'];oldy=np.array([d,w,E]);z=m.decode(oldy,V);check('random input unchanged',np.array_equal(oldy,[d,w,E]))
  compare_state(z,d,w,V,E)
  for k in ('T','v','i','l'):bound('random inverse '+k,(z[k]-s[k])/max(1e-15,abs(s[k])),3e-7)
  label='mixed'if z['i'] and z['l'] else 'ice'if z['i'] else 'liquid'if z['l'] else 'gas'
  cases[label]=cases.get(label,0)+1
  entropy_search(z,d,w,V,E,rng,15)
  if i%5==0:thermodynamic_diff(z,d,w,V)
 # Pure-vapor / nearly saturated held-out controls with gas-phase H2O
 # mole fractions near unity; zero dry component remains outside domain.
 rich=[]
 V=.001
 for d,w,T in [(1e-8,8e-6,300.),(1e-8,.0001,300.),(1e-5,1e-5,310.),(1e-6,.01,280.),(1e-7,.1,270.),(1e-6,1e-6,155.),(1e-7,1e-12,309.)]:
  s=m.at_equil(T,d,w,V);z=m.decode([d,w,s['U']],V);compare_state(z,d,w,V,s['U'])
  check('rich vapor admissible',z['xv']>0 and z['xv']<1)
  rich.append(dict(T=T,xv=z['xv'],P=z['P'],waterVapour=z['v'],waterIce=z['i'],waterLiquid=z['l']))
 check('nearly pure H2O gas covered',max(a['xv']for a in rich)>.999)
 # Unsupported conditions reject atomically; neither gas composition nor
 # finite source outside stated bounds can lead to fabricated output.
 d=j['stock']['dry'];w=j['stock']['water'];V=j['stock']['V'];U=j['stock']['U']
 for y,vv in [([0,w,U],V),([d,-1,U],V),([d,w,U],w/917),([d,w,float('nan')],V),([d*100,w,U],V),([d,w,-1e10],V),([d,w,1e10],V),([d,w,U],float('inf'))]:
  y=np.array(y);o=y.copy()
  try:m.phase(y,vv)
  except (ValueError,ArithmeticError):check('unsupported state atomic reject',np.array_equal(y,o,equal_nan=True))
  else:raise AssertionError('unsupported accepted')
 # finite source bound: all source capacities and states from same Q208 endpoint
 a=np.load(D/'Q-208/mineral.npz');x=j['isolatedDirectContact'];check('direct-contact source SHA',sha(D/'Q-208/mineral.npz')==x['archiveSHA'])
 y=a['steps_y'][-1];C=a['cap'];Ts=a['steps_T'][-1];check('direct-contact exact opening',np.array_equal(y,x['opening']) and np.array_equal(C,x['sourceC_J_m2_K']) and np.array_equal(Ts,x['sourceT']))
 T=x['sourceClosingT'];s=x['closing'];d,w,U=y;compare_state(s,d,w,V,s['U'])
 eq=partition(T,d,w,V,s['v'],1.)
 bound('direct-contact finite energy Jm2',eq[0]+C.sum()*T-(U+C@Ts),3e-7)
 bound('direct-contact two-body Q',C@(Ts-T)-(eq[0]-U),3e-7)
 check('direct-contact entropy increases',s['S']-m.decode(y,V)['S']+float(C@np.log(T/Ts))>0)
 for r in j['dissolutionSensitivity']:
  bound('dissolved CO2 moles finite',r['gasCO2Moles']+r['aqueousCO2Moles']-r['initialCO2Moles'],1e-17)
  z=m.at_equil(r['T'],d,w,V)
  bound('dissolution Henry relation',r['aqueousCO2Moles']-r['HenryK_mol_kg_Pa']*z['l']*r['partialAfterPa'],2e-17)
 mp_checks()
 out=dict(status='PASS',checks=sum(counts.values()),groups=counts,worst=worst,randomCases=cases,richVaporControls=rich,modelSHA=sha(P/'model.py'),resultsSHA=sha(P/'results.json'))
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
