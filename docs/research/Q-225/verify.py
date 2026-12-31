"""Independent thermodynamic and mechanical ledgers, primary saturation
comparators and fixed-enthalpy competing allocations. No fitting.
"""
from model import *
import json,hashlib,time
from collections import defaultdict
from scipy.integrate import quad
J=json.loads((P/'results.json').read_text());count=0;worst=defaultdict(float)
def chk(test,key='assert'):
 global count
 count+=1
 if not test:raise AssertionError(key)
def close(a,b,tol,key):
 a,b=np.asarray(a,np.longdouble),np.asarray(b,np.longdouble);v=float(np.max(abs(a-b)));worst[key]=max(worst[key],v);chk(v<=tol,(key,v,tol,a,b))
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
ld=np.longdouble

def primitive(T,k):
 # Independent longdouble MK equations and derivatives. Source Q45 water
 # reference gauge, Q218 liquid shift shared only via triple equality.
 t=ld(T)
 if k=='ice':return ld('9.550426')-ld('5723.265')/t+ld('3.53068')*np.log(t)-ld('.00728332')*t,ld('5723.265')/(t*t)+ld('3.53068')/t-ld('.00728332')
 A=ld('54.842763')-ld('6763.22')/t-ld('4.210')*np.log(t)+ld('.000367')*t
 B=ld('53.878')-ld('1331.22')/t-ld('9.44523')*np.log(t)+ld('.014025')*t
 da=ld('6763.22')/(t*t)-ld('4.210')/t+ld('.000367');db=ld('1331.22')/(t*t)-ld('9.44523')/t+ld('.014025')
 zz=np.tanh(ld('.0415')*(t-ld('218.8')))
 return A+zz*B,da+ld('.0415')*(1-zz*zz)*B+zz*db
SHIFT=primitive(TM,'ice')[0]-primitive(TM,'liquid')[0]

def log_sat(T,k):return primitive(T,k)[0]+(SHIFT if k=='liquid' else 0.)
def hv(T):return ld(CPV)*ld(T)+ld(old.OFF)
def hc(T,k):return hv(T)-ld(RV)*ld(T)**2*primitive(T,k)[1]
def sv(T,pv):return ld(CPV)*np.log(ld(T)/TM)-ld(RV)*np.log(ld(pv)/PR)
def sc(T,k):return sv(T,np.exp(log_sat(T,k)))-(hv(T)-hc(T,k))/ld(T)
def h_state(T,d,v,i,l,C,P0):
 U=ld(C)*T+ld(d)*(CP-R)*T+ld(v)*(hv(T)-RV*ld(T))+ld(i)*(hc(T,'ice')-PR*VI)+ld(l)*(hc(T,'liquid')-PR*VL)
 Vg=(ld(d)*R+ld(v)*RV)*ld(T)/P0;V=Vg+ld(i)*VI+ld(l)*VL;pd=ld(d)*R*T/Vg;pv=ld(v)*RV*T/Vg
 S=ld(C)*np.log(ld(T)/TM)+ld(d)*(CP*np.log(ld(T)/TM)-R*np.log(pd/PR))+(ld(v)*sv(T,pv)if v else 0)+(ld(i)*sc(T,'ice')if i else 0)+(ld(l)*sc(T,'liquid')if l else 0)
 return dict(U=U,H=U+ld(P0)*V,V=V,Vg=Vg,pd=pd,pv=pv,S=S)
def Gdiff(T,P0):return ld(RV)*T*(log_sat(T,'liquid')-log_sat(T,'ice'))+(ld(P0)-PR)*(VL-VI)
def verify_state(s,eq=True):
 T,P0,d,w,C,v,i,l=[s[k] for k in ('T','P','d','w','C','v','i','l')]
 chk(LO<=T<=HI and PMIN<=P0<=PMAX,'state T/P');chk(min(v,i,l)>=0 and d>0,'nonnegative stocks');close(v+i+l,w,2e-12,'water ledger')
 a=h_state(T,d,v,i,l,C,P0)
 for k in ('U','H'):close(a[k],s[k],max(3e-7,1.5e-14*abs(s[k])),k)
 close(a['S'],s['S'],max(3e-8,1.5e-14*abs(s['S'])),'entropy independent');close(a['V'],s['V'],max(3e-13,1.5e-14*s['V']),'volume');close(a['Vg'],s['Vg'],max(3e-13,1.5e-14*s['Vg']),'gas volume')
 close(a['pv'],s['pv'],3e-9,'partial pv');close(a['pd'],s['pd'],3e-9,'partial pd');close(s['pv']+s['pd'],P0,2e-10,'total P');close(s['H']-s['U'],P0*s['V'],max(2e-7,2e-15*abs(s['H'])),'H-U=pV');close(s['xv'],s['pv']/P0,1e-14,'mole fraction')
 if eq and v>0:
  # At positive retained condensed stock the corresponding chemical
  # affinity is zero. Absent stable phase cannot supersaturate. Only
  # compare metastable solid/liquid candidates in narrow coexistence band.
  for k,m,vol in [('ice',i,VI),('liquid',l,VL)]:
   if m==0 and (k=='ice' and T>TM+.02 or k=='liquid' and T<TM-.02):continue
   chem=ld(RV)*T*(np.log(a['pv'])-log_sat(T,k))-(ld(P0)-PR)*vol
   if m>0:close(chem,0.,5e-5,'retained phase chemical eq')
   else:chk(chem<=5e-5,('absent phase positive affinity',s,k,float(chem)))
  g=Gdiff(T,P0)
  if i and l:close(g,0.,5e-5,'ice-liquid Gibbs equality')
  elif i:chk(g>=-5e-5,'ice stable')
  elif l:chk(g<=5e-5,'liquid stable')
 return a

def independent_competing(s):
 # Independently solve H(T) for selected finite alternative v and L shares.
 # Only candidate temperatures on physically bounded stable branch windows
 # (tiny near-triple metastable continuation for mixture) included.
 d,w,C,P0=s['d'],s['w'],s['C'],s['P'];H=s['H'];maxGain=-math.inf;n=0
 tm=brentq(lambda t:float(Gdiff(t,P0)),TM-.02,TM+.02,xtol=1e-12)
 vbase=s['v'];vals=np.unique(np.clip(np.r_[0.,w,vbase,np.linspace(0,w,25),vbase+w*np.array([-1e-3,-1e-4,-1e-5,-1e-6,1e-6,1e-5,1e-4,1e-3])],0,w))
 for v in vals:
  for frac in [0.,.1,.5,.9,1.]:
   i=(w-v)*(1-frac);l=w-v-i
   if i and l:lo,hi=tm-.02,tm+.02
   elif i:lo,hi=LO,tm+.02
   elif l:lo,hi=tm-.02,HI
   else:lo,hi=LO,HI
   def fn(t):return float(h_state(t,d,float(v),float(i),float(l),C,P0)['H']-H)
   if fn(lo)>0 or fn(hi)<0:continue
   t=brentq(fn,lo,hi,xtol=1e-11);a=h_state(t,d,float(v),float(i),float(l),C,P0);gain=float(a['S']-s['S']);chk(gain<=max(2e-7,1e-13*abs(s['S'])),('competing state entropy higher',gain,s));maxGain=max(maxGain,gain);n+=1
 return n,maxGain if n else None

def main():
 for f,h in J['archives'].items():chk(sha(D/f)==h,('source hash',f))
 ins=J['sourceInitial'];a=np.load(D/'Q-208/mineral.npz');close(a['steps_y'][-1],ins['pore'],0.,'source actual y');close(a['steps_T'][-1],ins['T'],0.,'source actual T');close(a['cap'],ins['C'],0.,'source actual C');close(ins['E'],ld(ins['pore'][2])+np.dot(np.array(ins['T'],ld),np.array(ins['C'],ld)),2e-7,'source energy actual')
 st=J['warmDirect'];verify_state(st);close(st['U'],ins['E'],3e-7,'direct source energy');chk(st['S']>=ins['S'],'direct entropy increase')
 # Reversible endpoint pressure change accounting: independent trapezoidal
 # V dP integral refined on logP and compared to -dU; external heat zero.
 ser=J['serial'];target=st['U']-ser[-1]['U'];w0=sum(.5*(a['P']+b['P'])*(b['V']-a['V'])for a,b in zip(ser,ser[1:]));close(w0,J['serialWork'],1e-8,'serial work evidence')
 for a in ser:
  close(a['S'],st['S'],1e-7,'serial S');close(a['v']+a['i']+a['l'],st['w'],2e-13,'serial water')
 # The adaptive independent integration is in P, not V. Break precisely
 # at the two phase transitions to avoid miscounting narrow latent plateau.
 p1,p0=ser[-1]['P'],ser[0]['P'];cuts=[math.log(c)for z in J['transitions']if z['mode']=='reversible' for c in (z['liquidAppearsPressure'],z['allCondensateLiquidPressure'])]
 def integrand(lp):
  pp=math.exp(lp);pp=min(PMAX,max(PMIN,pp));z=isobaric(st['d'],st['w'],st['C'],pp,st['S'],'S');return pp*z['V']
 val,err=quad(integrand,math.log(p1),math.log(p0),points=cuts,epsabs=1e-4,epsrel=5e-10,limit=250)
 calc=p1*ser[-1]['V']-p0*ser[0]['V']+val;close(calc,target,.003,'reversible integrated pdV')
 reports=[];cold=J['coldDirect'];verify_state(cold)
 for case,base in [(z,st)for z in J['releases']]+[(z,cold)for z in J['coldReleases']]:
  a=case['state'];verify_state(a);close(a['d'],base['d'],0.,'same dry');close(a['w'],base['w'],2e-13,'same water');close(a['C'],base['C'],0.,'same heatcap');close(case['heatIn'],0.,0.,'no external heat');close(base['U']-a['U'],case['workOut'],1e-9,'exact work debit');chk(case['workOut']>=0.,'expansion work');chk(a['V']>=base['V'],'volume expansion')
  if case['mode']=='load':close(case['workOut'],a['P']*(a['V']-base['V']),1e-5,'constant-load external work');chk(a['S']>=base['S']-1e-7,'load entropy nonnegative')
  else:close(a['S'],base['S'],1e-7,'reversible S')
  if a['P']<=PR:chk(a['l']==0.,'below triple no stable L')
  n,g=independent_competing(a);reports.append(dict(P=a['P'],mode=case['mode'],cold=base is cold,competingFeasible=n,maxEntropyGain=g))
 for t in J['transitions']:
  a=t['state'];verify_state(a);chk(a['i']>0 and a['l']>0,'actual intermediate plateau');chk(t['liquidAppearsPressure']<a['P']<t['allCondensateLiquidPressure'],'intermediate pressure');n,g=independent_competing(a);reports.append(dict(P=a['P'],mode=t['mode'],mixed=True,competingFeasible=n,maxEntropyGain=g))
 for x in J['chambers']:
  a=x['result'];verify_state(a);b=x['initial'];close(a['w'],b['w'],2e-13,'actual chamber conserved water');close(a['d'],b['d'],0.,'actual chamber dry');close(a['H'],b['H'],3e-6,'actual chamber H');close(a['P'],b['P'],0.,'actual chamber pressure');chk(a['S']>=b['S']-1e-7,'actual chamber entropy');chk(a['l']==0.,'whole equilibrium no liquid');close(x['constantPWork'],a['P']*(a['V']-b['V']),1e-9,'actual chamber P work')
 for r in J['overlaps']:
  a,b=r['newRigid'],r['newIsobaric'];verify_state(a);verify_state(b);qold=r['legacy'];close(a['T'],qold['T'],2e-9,'Q218 T parity');close([a['v'],a['i'],a['l']],[qold['v'],qold['i'],qold['l']],2e-8,'Q218 masses parity');close(a['U'],qold['U'],3e-6,'Q218 U parity');close(a['V'],b['V'],2e-9,'rigid/piston same geometry');close([a['v'],a['i'],a['l']],[b['v'],b['i'],b['l']],2e-8,'rigid/piston phases');close(a['T'],b['T'],2e-9,'rigid/piston T')
 for w in J['windows']:
  d,water=w['d'],w['w'];th=w['threshold'];pvfrac=water*RV/(d*R+water*RV)
  if th['minimumPressure'] is not None:
   pp=th['minimumPressure'];tm=brentq(lambda t:float(Gdiff(t,pp)),TM-.02,TM+.02);eq=np.exp(log_sat(tm,'liquid')+(pp-PR)*VL/(RV*tm));close(pp*pvfrac,eq,1e-8,'inventory threshold')
  else:chk(water<th['minimumWaterRequiredInEnvelope'],'necessary whole-bank bound')
  for row in w['rows']:
   pp=row['P'];tm=row['Tm'];close(Gdiff(tm,pp),0.,3e-5,'window Gibbs equality');eq0=np.exp(log_sat(tm,'liquid')+(pp-PR)*VL/(RV*tm));pv=pp*pvfrac
   close(eq0,row['requiredPvAtMelt'],1e-8,'window saturation independent');close(pv,row['allVapourPv'],1e-9,'window available Pv')
   if row['liquidWindow'] is None:chk(pv<=eq0+1e-8,'no stable L window')
   else:
    lo,hi=row['liquidWindow'];chk(hi>=lo and lo==tm,'window bounded T');eq1=np.exp(log_sat(hi,'liquid')+(pp-PR)*VL/(RV*hi));chk(pv>eq0,'window lower saturated')
    if not row['upperCappedByDomain']:close(eq1,pv,1e-8,'window upper vapor limit')
    else:chk(pv>eq1,'cap 310 K')
 # Numerical check IAPWS official R14 Table 3 and independent reference
 # curves at held-out temperatures; coefficients do not enter model EOS.
 close(iapws_ice(230.),8.94735,5e-6,'IAPWS published verification table');close(iapws_liquid(TM),PR,.02,'IAPWS liquid near triple');
 for x in J['referenceSaturation']:
  ref=iapws_ice(x['T'])if x['kind']=='ice' else iapws_liquid(x['T']);close(ref,x['referenceP'],1e-9,'IAPWS reference reproduction');m=np.exp(log_sat(x['T'],x['kind']));close(m,x['modelP'],1e-8,'MK raw pressure');chk(abs(m/ref-1)<.002,'MK/IAPWS relative <0.2% on samples')
 # Reversible/constant load paths have no arbitrary energy addition and
 # reject unsupported pressure, nonfinite stock, invalid gas/pore volume.
 guards=0
 for call in [lambda:isobaric(0,1.,1.,600.,10.),lambda:isobaric(1.,-1.,1.,600.,10.),lambda:isobaric(1.,1.,-1.,600.,10.),lambda:isobaric(1.,1.,1.,40.,1e8),lambda:isobaric(1.,1.,1.,600.,-1.),lambda:isobaric(1.,1.,1.,600.,1e12),lambda:rigid(st['d'],st['w'],st['C'],1e-5,st['U']),lambda:pressure_release(st,40000.,'load'),lambda:pressure_release(st,600.,'instant-boiling'),lambda:pressure_release(st,40.,'load')]:
  snap=json.dumps(st,sort_keys=True)
  try:call()
  except ValueError:guards+=1;chk(json.dumps(st,sort_keys=True)==snap,'guard atomic')
  else:raise AssertionError('unsupported case accepted')
 report=dict(status='PASS',checks=count,worst=dict(worst),independentWork=dict(energyDifference=target,trapezoid=w0,quadrature=calc,errorEstimate=err,integrationResidual=calc-target),competing=reports,competingTotal=sum(z['competingFeasible']for z in reports),guards=guards)
 (P/'verification.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps(report,indent=2,allow_nan=False))
if __name__=='__main__':main()
