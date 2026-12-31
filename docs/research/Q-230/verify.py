"""Independent 4-variable equilibrium + finite-energy and entropy audits."""
import model as m
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.optimize import root,brentq
from scipy.special import expit
import mpmath as mp
P=m.P;D=m.D;c=m.c;q=m.q
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
R=8.31446261815324;RV=461.5;RD=q.R;MD=R/RD;MC=.0440095;VI=1/917.;VL=1/1000.;PR=611.657;TM=273.16;CPV=1871.5;OFF=2758805.814468;CP=q.CP*MD;CV=CP-R
cnt={};worst={}
def check(k,test):
 if not test:raise AssertionError(k)
 cnt[k]=cnt.get(k,0)+1
def err(k,x,t):
 x=abs(float(x));worst[k]=max(x,worst.get(k,0.))
 if x>t:raise AssertionError((k,x,t))
 cnt[k]=cnt.get(k,0)+1
def li(t):return 9.550426-5723.265/t+3.53068*math.log(t)-.00728332*t
def ll0(t):return 54.842763-6763.22/t-4.210*math.log(t)+.000367*t+math.tanh(.0415*(t-218.8))*(53.878-1331.22/t-9.44523*math.log(t)+.014025*t)
SHIFT=li(TM)-ll0(TM)
def ll(t):return ll0(t)+SHIFT
def deriv(t,ice):
 if ice:return 5723.265/t**2+3.53068/t-.00728332
 x=.0415*(t-218.8);a=53.878-1331.22/t-9.44523*math.log(t)+.014025*t
 return 6763.22/t**2-4.210/t+.000367+.0415*a/math.cosh(x)**2+math.tanh(x)*(1331.22/t**2-9.44523/t+.014025)
def condensed(t,ice):
 lp=li(t)if ice else ll(t);h=CPV*t+OFF-RV*t*t*deriv(t,ice);u=h-PR*(VI if ice else VL)
 S=CPV*math.log(t/TM)-RV*(lp-math.log(PR))-RV*t*deriv(t,ice)
 return u,S
def lk(t):return math.log(10)*(2385.73/t-14.0184+.0152642*t)-math.log(101325.)
def dh(t):return R*math.log(10)*(-2385.73+.0152642*t*t)
def independent(T,v,Daq,F,d,w,V,tag,Va=m.VA,PH=m.PH):
 n=d/MD;N=n*tag;ni=n-N;nc=N-Daq;I=(w-v)*(1-F);L=(w-v)*F;G=V-I*VI-L*VL-Daq*Va
 assert min(v,G,ni,nc)>0 and 0<=Daq<N and 0<=F<=1 and I>=0 and L>0
 pv=v*RV*T/G;pc=nc*R*T/G;pi=ni*R*T/G;pp=pv+pc+pi;b=Daq/L
 ui,si=condensed(T,True);ul,sl=condensed(T,False)
 U=n*CV*T+v*((CPV-RV)*T+OFF)+I*ui+L*ul+Daq*(dh(T)+R*T-PH*Va)
 ss=CP*math.log(T/TM)
 S=ni*(ss-R*math.log(pi/PR))+nc*(ss-R*math.log(pc/PR))+v*(CPV*math.log(T/TM)-RV*math.log(pv/PR))+I*si+L*sl
 if Daq:S+=Daq*(ss+R*(lk(T)+math.log(PR))+dh(T)/T-R*(math.log(b)-1))
 S+=R*(N*math.log(N/n)+ni*math.log(ni/n))
 mi=math.log(pv)-li(T)-(pp-PR)*VI/(RV*T)
 ml=math.log(pv)-ll(T)-(pp-PR)*VL/(RV*T)+(R/RV)*b
 mc=math.log(b)-lk(T)-math.log(pc)+(pp-PH)*Va/(R*T) if Daq else -math.inf
 return dict(T=T,U=U,S=S,F=U-T*S,P=pp,pv=pv,pC=pc,pI=pi,void=G,v=v,i=I,l=L,D=Daq,N=N,gasC=nc,gasInert=ni,mi=mi,ml=ml,mc=mc,frac=F)
def logit(x):return math.log(x/(1-x))
def oracle(E,d,w,V,tag):
 N=d/MD*tag
 # Initial fraction from crude latent-energy interpolation at pure triple,
 # *not* from Q230 output. v and D from rough ideal gas/linear Henry estimate.
 a=q.melt(d,w,V,0.)['U'];b=q.melt(d,w,V,1.)['U']
 f0=float(np.clip((E-a)/(b-a),1e-8,1-1e-8))
 t0=273.155;iv=(1-f0)*VI+f0*VL
 v0=math.exp(li(t0))*(V-w*iv)/(RV*t0);G=V-w*iv
 kappa=math.exp(lk(t0))*w*f0*R*t0/G
 D0=kappa/(1+kappa)
 def unpack(x):return x[0],w*expit(x[1]),N*expit(x[2]),expit(x[3])
 def fun(x):
  T,v,aq,F=unpack(x)
  if not 273.09<T<273.19 or not (0<v<w and 0<aq<N and 0<F<1):return np.array([10+abs(T-273.15)]*4)
  z=independent(T,v,aq,F,d,w,V,tag)
  return [z['mi'],z['ml'],z['mc'],(z['U']-E)/max(1.,abs(E))]
 x0=[t0,logit(v0/w),logit(np.clip(D0,1e-10,1-1e-10)),logit(f0)]
 rr=root(fun,x0,method='hybr',options={'xtol':1e-11,'maxfev':500})
 # A numerical nonlinear solve may report no progress after reaching
 # roundoff; certify the residual, not solver status alone.
 err('independent four-variable residual',max(abs(np.asarray(fun(rr.x)))),2e-10)
 return independent(*unpack(rr.x),d,w,V,tag)
def compare(z,E,d,w,V,tag,do_oracle=True):
 err('water mass',(z['v']+z['i']+z['l']-w)/max(w,1e-20),3e-15)
 err('carbon moles',(z['gasC']+z['D']-z['N'])/max(z['N'],1e-20),3e-15)
 err('dry mass',(z['backgroundMass']+z['carbonGasMass']+z['carbonAqMass']-d)/d,3e-15)
 err('rigid volume',(z['void']+z['i']*VI+z['l']*VL+z['D']*m.VA-V)/V,3e-15)
 err('U closure',(z['U']-E)/max(1,abs(E)),1e-10)
 if not z['l'] or not tag:return
 F=z['l']/(z['i']+z['l'])
 a=independent(z['T'],z['v'],z['D'],F,d,w,V,tag)
 for k in ('U','S','P','pv','pC','pI','void','i','l','N','gasC'):
  err('independent direct '+k,(a[k]-z[k])/max(abs(z[k]),1e-14),2e-9)
 err('vapor-liquid normalized chemical residual',a['ml'],2e-10)
 err('carbon normalized chemical residual',a['mc'],2e-10)
 if 1e-7<F<1-1e-7:
  err('vapor-ice normalized chemical residual',a['mi'],2e-10)
  if do_oracle:
   o=oracle(E,d,w,V,tag)
   check('independent accepted temperature',o['T']>=m.TMIN-1e-10)
   for k in ('T','v','D','l','P','pC','S'):
    err('four-variable independent '+k,(o[k]-z[k])/max(abs(z[k]),1e-13),2e-8)
 else:check('stable all-liquid KKT',a['mi']<=2e-10 if F>=1-1e-7 else abs(a['mi'])<2e-10)
def competitors(z,E,d,w,V,tag,rng,n=30):
 if not(z['i']>0 and z['l']>0):return
 N=z['N']
 for i in range(n):
  T=float(rng.uniform(m.TMIN,TM))
  v=min(w*.5,max(w*1e-14,z['v']*math.exp(float(rng.uniform(-1.,1.)))))
  Daq=N*float(rng.uniform(.00001,.99999))
  ui,_=condensed(T,True);ul,_=condensed(T,False)
  u0=d/MD*CV*T+v*((CPV-RV)*T+OFF)+(w-v)*ui+Daq*(dh(T)+R*T-m.PH*m.VA)
  F=(E-u0)/((w-v)*(ul-ui))
  if not 0<F<1 or Daq/((w-v)*F)>.02:continue
  p=independent(T,v,Daq,F,d,w,V,tag)
  if p['P']>50000:continue
  err('competitor finite energy',(p['U']-E)/max(1.,abs(E)),2e-15)
  excess=p['S']-z['S'];worst['max entropy competitor excess']=max(worst.get('max entropy competitor excess',-1e9),excess)
  check('sample entropy maximum',excess<2e-10*max(1.,abs(z['S'])))
def mpcheck(z,d,w,V,tag):
 if not(z['i']>0 and z['l']>0)or min(z['i'],z['l'])<1e-3:return
 mp.mp.dps=48
 n=mp.mpf(str(d))/mp.mpf(str(MD));N=n*mp.mpf(str(tag));ni=n-N;RR=mp.mpf(str(R));r=mp.mpf(str(RV));cp=mp.mpf(str(CP));pr=mp.mpf(str(PR));tm=mp.mpf(str(TM));mw=mp.mpf(str(w));va=mp.mpf(str(m.VA));ph=mp.mpf(str(m.PH));vi=1/mp.mpf(917);vl=mp.mpf('.001')
 def lsi(t):return mp.mpf('9.550426')-mp.mpf('5723.265')/t+mp.mpf('3.53068')*mp.log(t)-mp.mpf('.00728332')*t
 def lsl(t):return mp.mpf('54.842763')-mp.mpf('6763.22')/t-mp.mpf('4.210')*mp.log(t)+mp.mpf('.000367')*t+mp.tanh(mp.mpf('.0415')*(t-mp.mpf('218.8')))*(mp.mpf('53.878')-mp.mpf('1331.22')/t-mp.mpf('9.44523')*mp.log(t)+mp.mpf('.014025')*t)+mp.mpf(str(SHIFT))
 def logK(t):return mp.log(10)*(mp.mpf('2385.73')/t-mp.mpf('14.0184')+mp.mpf('.0152642')*t)-mp.log(101325)
 def free(t,v,a,F,vol):
  I=(mw-v)*(1-F);L=(mw-v)*F;G=vol-I*vi-L*vl-a*va;nc=N-a
  pC=nc*RR*t/G;pI=ni*RR*t/G;pv=v*r*t/G
  sg=cp*mp.log(t/tm);gv=cp*t-t*sg
  hv=mp.mpf(str(CPV))*t+mp.mpf(str(OFF));sv=mp.mpf(str(CPV))*mp.log(t/tm)
  gas=ni*(gv-RR*t+RR*t*mp.log(pI/pr))+nc*(gv-RR*t+RR*t*mp.log(pC/pr))+v*(hv-t*sv-r*t+r*t*mp.log(pv/pr))
  si=hv-t*(sv-r*(lsi(t)-mp.log(pr)))-pr*vi;sl=hv-t*(sv-r*(lsl(t)-mp.log(pr)))-pr*vl
  sol=a*(gv-RR*t*(logK(t)+mp.log(pr))-ph*va+RR*t*(mp.log(a/L)-1))
  gauge=-t*RR*(N*mp.log(N/n)+ni*mp.log(ni/n))
  return gas+I*si+L*sl+sol+gauge
 t,v,a,F,vol=[mp.mpf(str(x))for x in (z['T'],z['v'],z['D'],z['l']/(z['i']+z['l']),V)]
 err('independent high precision Helmholtz',(free(t,v,a,F,vol)-z['F'])/max(1.,abs(z['F'])),2e-12)
 err('dF/dT=-S',(mp.diff(lambda x:free(x,v,a,F,vol),t)+z['S'])/max(abs(z['S']),1.),2e-12)
 err('dF/dV=-P',(mp.diff(lambda x:free(t,v,a,F,x),vol)+z['P'])/max(abs(z['P']),1.),2e-12)
 err('dF/dv J/kg',mp.diff(lambda x:free(t,x,a,F,vol),v),5e-5)
 err('dF/dD J/mol',mp.diff(lambda x:free(t,v,x,F,vol),a),5e-6)
 err('dF/dphase fraction J/m2',mp.diff(lambda x:free(t,v,a,x,vol),F),5e-6)
def main():
 j=json.load(open(P/'results.json'));d,w,V,U=[j['stock'][k] for k in ('dry','water','V','U')];rng=np.random.default_rng(230)
 for file,h in j['sources'].items():check('source SHA',sha(D/file)==h)
 for x in j['coldParity']:
  a=np.load(D/x['file']);check('cold SHA',sha(D/x['file'])==x['SHA'])
  for y in a['steps_y']:
   for law in ('HD','Zheng'):
    check('bitwise cold Q224',m.decode(y,V,.89,law)==c.decode(y,V,.89,law))
 for x in j['warmParity']:
  y=[d,w,x['U']];k=[y,V,x['tag'],x['law'],x['Va'],x['PH']]
  check('exact warm Q224',m.decode(*k)==c.decode(*k))
 j218=json.load(open(D/'Q-218/results.json'))
 for x in j218['calorimetryControls']:
  y=[d,w,x['state']['U']];check('zero tag exact all Q218 phases',m.decode(y,V,0,'Zheng')==c.decode(y,V,0,'Zheng'))
 # Independent onset threshold analytic; end threshold solve simultaneous
 # ice/water/carbon affinities at the source lower temperature.
 T=m.TMIN;a=q.at(T,d,w,V,0.);K=math.exp(lk(T));pc=a['pd']
 delta=RV*T*(ll(T)-li(T))+(a['P']-PR)*(VL-VI)
 alpha0=delta/(R*T*K*pc*math.exp(-(a['P']-m.PH)*m.VA/(R*T)))
 err('independent alpha onset threshold',alpha0-j['thresholds']['alpha_at_fraction_0.0'],2e-12)
 def fun(x):
  v=w*expit(x[0]);f=expit(x[1]);Daq=d/MD*f*expit(x[2]);z=independent(T,v,Daq,1.,d,w,V,f)
  return [z['mi'],z['ml'],z['mc']]
 r=root(fun,[logit(1e-5/w),logit(.8),logit(.6)],options={'xtol':1e-11})
 err('independent alpha end threshold residual',max(abs(np.array(fun(r.x)))),2e-10)
 err('independent alpha end threshold',expit(r.x[1])-j['thresholds']['alpha_at_fraction_1.0'],2e-10)
 # cold trace proof sufficient stability against all b in admitted interval
 T=j['groups'][0]['coldTraceProofUpperT'];s=q.at(T,d,w,V,0.)
 err('cold trace proof affinity',RV*T*(ll(T)-li(T))+(s['P']-PR)*(VL-VI)-R*T*.02,2e-7)
 for x in j['pureIce']:
  y=[d,w,x['openingU']]
  if x['accepted']:
   z=m.decode(y,V,x['tag']);compare(z,y[2],d,w,V,x['tag'],False)
   if 'traceStabilityMargin'in z:check('cold sufficient chemical bound',z['traceStabilityMargin']>=0.)
  else:
   try:m.decode(y,V,x['tag'])
   except ValueError:check('strict cold source gap rejected',True)
   else:raise AssertionError('gap accepted')
 for x in j['accepted']:
  z=x['inverse'];E=x['openingU'];tag=x['tag'];now=m.decode([d,w,E],V,tag)
  check('accepted replay exact dictionary',now==z)
  check('accepted phase T source',z['T']>=m.TMIN-1e-10)
  compare(z,E,d,w,V,tag);competitors(z,E,d,w,V,tag,rng);mpcheck(z,d,w,V,tag)
  F=z['l']/(z['i']+z['l'])
  if x['kind']=='supported mixed boundary':err('requested F inverse',F-x['requestedFraction'],5e-12)
 for x in j['unsupportedAnalyticDiagnostics']:
  z=x['conditional'];check('diagnostic explicitly below source',z['T']<m.TMIN and z['belowSourceT'])
  try:answer=m.decode([d,w,z['U']],V,x['tag'])
  except ValueError:check('no extrapolated state returned',True)
  else:check('no extrapolated liquid returned',answer['l']==0.)
 # Heldout varied actual-like rigid stocks selected before solve. Fail
 # unsupported fraction rather than constraining the temperature.
 accepted=0;rejected=0
 for i in range(100):
  vv=float(10**rng.uniform(-3,-1.7));ww=917*vv*float(rng.uniform(.4,.8))
  dd=float(rng.uniform(3000,35000)*(vv-ww/917)/(RD*310.));tag=float(rng.uniform(.03,.9));F=float(rng.uniform(.15,.85))
  try:z=m.coexist(dd,ww,vv,tag,F)
  except ValueError:rejected+=1;continue
  E=z['U'];y=np.array([dd,ww,E]);s=m.decode(y,vv,tag);check('heldout input immutable',np.array_equal(y,[dd,ww,E]))
  compare(s,E,dd,ww,vv,tag);err('heldout phase fraction',s['l']/(s['i']+s['l'])-F,1e-10)
  competitors(s,E,dd,ww,vv,tag,rng,12)
  if accepted%8==0:mpcheck(s,dd,ww,vv,tag)
  accepted+=1
 check('heldout breadth',accepted>=60 and rejected>0)
 for x in j['contacts']:
  check('contact source SHA',sha(D/x['source'])==x['SHA']);a=json.load(open(D/x['source']))
  check('contact archived surface source',x['openingSurfaceE']==a['openingE'] and x['F']==a['F'] and x['K']==a['K'])
  y=np.array(x['openingY']);E=x['openingSurfaceE'];tag=x['tag'];s0=x['openingPore']
  for h in x['meta']['history']:
   yy=np.array(h['y']);z=m.decode(yy,x['V'],tag);compare(z,yy[2],yy[0],yy[1],x['V'],tag,False)
   err('contact finite U',h['E']+yy[2]-x['openingSurfaceE']-x['openingY'][2],6e-8)
   err('contact transferred energy',yy[2]-y[2]-h['heat'],2e-9)
   check('contact fixed stocks',np.array_equal(yy[:2],y[:2]) and z['N']==s0['N'])
   check('contact positive entropy',h['dS']>=-1e-7)
   y=yy;E=h['E']
  z=x['closingPore'];ph=lambda z:'mixed'if z['i']>0 and z['l']>0 else 'ice'if z['i']>0 else 'liquid'
  check('explicit boundary transition',x['name']==ph(s0)+'-to-'+ph(z))
 for x in j['rejects']:
  if 'U'in x:
   y=np.array([d,w,x['U']]);o=y.copy()
   try:m.decode(y,V,x['tag'],x['law'])
   except ValueError:check('unsupported state atomic reject',np.array_equal(y,o))
   else:raise AssertionError('unsupported accepted')
  else:check('finite contact atomic archive',x['unchanged'])
 for tag,law in [(1.,'HD'),(-.1,'HD'),(.1,'invalid')]:
  y=np.array([d,w,U]);o=y.copy()
  try:m.decode(y,V,tag,law)
  except ValueError:check('invalid inputs atomic reject',np.array_equal(y,o))
  else:raise AssertionError('invalid accepted')
 out=dict(status='PASS',checks=sum(cnt.values()),groups=cnt,worst=worst,heldoutAccepted=accepted,heldoutRejected=rejected,modelSHA=sha(P/'model.py'),resultsSHA=sha(P/'results.json'))
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
