"""Independent three-variable log-chemical-potential / energy oracle."""
from pathlib import Path
import math,json,hashlib
import numpy as np
from scipy.optimize import least_squares,brentq
from scipy.special import expit
import mpmath as mp
import model as m
P=m.P;D=m.D;q=m.q
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
R=8.31446261815324;RV=461.5;RD=q.R;MD=R/RD;MC=.0440095;VM=1/1000.;PR=611.657;TM=273.16
cp=q.CP*MD;cv=cp-R
CPV=1871.5;OFF=2758805.814468
counts={};worst={}
def check(k,test):
 if not test:raise AssertionError(k)
 counts[k]=counts.get(k,0)+1
def err(k,x,t):
 x=abs(float(x));worst[k]=max(x,worst.get(k,0.))
 if x>t:raise AssertionError((k,x,t))
 counts[k]=counts.get(k,0)+1
def lp0(T):return 54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T)
SHIFT=(9.550426-5723.265/TM+3.53068*math.log(TM)-.00728332*TM)-lp0(TM)
def lp(T):return lp0(T)+SHIFT
def dl(T):
 a=.0415*(T-218.8);b=53.878-1331.22/T-9.44523*math.log(T)+.014025*T
 return 6763.22/T**2-4.210/T+.000367+.0415*b/math.cosh(a)**2+math.tanh(a)*(1331.22/T**2-9.44523/T+.014025)
# Independent source-magnitude expressions. No m.henry in oracle.
H0=math.sqrt(87.16*87.61);H1=math.sqrt(204.9*206.6)
zB=math.log(H1/H0)/(1/308.08-1/278.15)
def logK(T,law):
 if law=='HD':return math.log(10)*(2385.73/T-14.0184+.0152642*T)-math.log(101325.)
 return -math.log(.01801528*1e6*H0)-zB*(1/T-1/278.15)
def energy_slope(T,law):
 return R*math.log(10)*(-2385.73+.0152642*T*T) if law=='HD' else R*zB
def props(T,v,a,d,w,V,f,law,Va,PH):
 n=d/MD;N=n*f;ni=n-N;nc=N-a;L=w-v;G=V-L*VM-a*Va
 assert min(v,L,G,nc,ni)>0 and 0<=a<N
 pc=nc*R*T/G;pi=ni*R*T/G;pv=v*RV*T/G;P=pc+pi+pv
 lk=logK(T,law);dh=energy_slope(T,law)
 u=n*cv*T+v*((CPV-RV)*T+OFF)+L*(CPV*T+OFF-RV*T*T*dl(T)-PR*VM)+a*(dh+R*T-PH*Va)
 ss=cp*math.log(T/TM)
 sv=lambda p:CPV*math.log(T/TM)-RV*math.log(p/PR)
 S=ni*(ss-R*math.log(pi/PR))+nc*(ss-R*math.log(pc/PR))+v*sv(pv)+L*(CPV*math.log(T/TM)-RV*(lp(T)-math.log(PR))-RV*T*dl(T))
 if a:S+=a*(ss+R*(lk+math.log(PR))+dh/T-R*(math.log(a/L)-1))
 S+=R*(N*math.log(N/n)+ni*math.log(ni/n)) if N else 0.
 muW=math.log(pv)-lp(T)-(P-PR)*VM/(RV*T)+(R/RV)*a/L
 muC=math.log(a/L)-lk-math.log(pc)+(P-PH)*Va/(R*T) if a else -math.inf
 return dict(T=T,U=u,S=S,F=u-T*S,P=P,pv=pv,pC=pc,pI=pi,void=G,v=v,l=L,D=a,N=N,gasC=nc,gasInert=ni,muW=muW,muC=muC)
def oracle(E,d,w,V,f,law,Va,PH,T0):
 n=d/MD;N=n*f;lo,hi=m.LIMITS[law]
 def unpack(x):return x[0],w*expit(x[1]),N*expit(x[2])
 def res(x):
  T,v,a=unpack(x);p=props(T,v,a,d,w,V,f,law,Va,PH)
  return [p['muW'],p['muC'],(p['U']-E)/max(1000.,abs(E))]
 # Opening estimates only from analytical gas saturation and finite Henry,
 # not from Q224 solution or its nested mass roots.
 v0=min(w*.5,max(w*1e-14,math.exp(lp(T0))*(V-w*VM)/(RV*T0)))
 xx=least_squares(res,[T0,math.log(v0/(w-v0)),0.],bounds=([lo,-35.,-30.],[hi,20.,30.]),
    x_scale=[20.,4.,4.],xtol=1e-13,ftol=1e-13,gtol=1e-15,max_nfev=300)
 err('independent log oracle chemical and energy residual',max(abs(np.asarray(res(xx.x)))),5e-10)
 return props(*unpack(xx.x),d,w,V,f,law,Va,PH)
def compare(z,E,d,w,V,f,law,Va,PH,oracle_test=True):
 err('water mass',(z['v']+z['i']+z['l']-w)/max(w,1e-30),3e-15)
 err('carbon moles',(z['gasC']+z['D']-z['N'])/max(z['N'],1e-30),3e-15)
 err('dry mass',(z['backgroundMass']+z['carbonGasMass']+z['carbonAqMass']-d)/d,3e-15)
 err('gas-pore volume',(z['void']+z['l']*VM+z['i']/917.+z['D']*Va-V)/V,3e-15)
 err('U closure',(z['U']-E)/max(1.,abs(E)),5e-12)
 if not f or not z['D']:return
 a=props(z['T'],z['v'],z['D'],d,w,V,f,law,Va,PH)
 for k in ('U','S','P','pC','pI','pv','void','l','N','gasC'):
  err('independent stock '+k,(a[k]-z[k])/max(abs(z[k]),1e-20),4e-12)
 err('water chemical potential normalized',a['muW'],4e-11);err('carbon chemical potential normalized',a['muC'],4e-11)
 check('trace and wet',0<z['molality']<=.02 and z['l']>0 and z['P']<=50000)
 if oracle_test:
  o=oracle(E,d,w,V,f,law,Va,PH,min(max(q.decode([d,w,E],V)['T'],m.LIMITS[law][0]+1e-5),m.LIMITS[law][1]-1e-5))
  for k in ('T','v','D','l','P','pC','S'):
   err('three-variable independent root '+k,(o[k]-z[k])/max(abs(z[k]),1e-20),1e-9)
def thermo_mp(z,d,w,V,f,law,Va,PH):
 mp.mp.dps=45
 n=mp.mpf(str(d))/mp.mpf(str(MD));N=n*mp.mpf(str(f));ni=n-N
 RR=mp.mpf(str(R));r=mp.mpf(str(RV));c=mp.mpf(str(cp));cV=c-RR;pr=mp.mpf(str(PR));tm=mp.mpf(str(TM));mw=mp.mpf(str(w));va=mp.mpf(str(Va));ph=mp.mpf(str(PH));vl=mp.mpf('.001')
 def ls(t):
  return mp.mpf('54.842763')-mp.mpf('6763.22')/t-mp.mpf('4.210')*mp.log(t)+mp.mpf('.000367')*t+mp.tanh(mp.mpf('.0415')*(t-mp.mpf('218.8')))*(mp.mpf('53.878')-mp.mpf('1331.22')/t-mp.mpf('9.44523')*mp.log(t)+mp.mpf('.014025')*t)+mp.mpf(str(SHIFT))
 def lk(t):
  if law=='HD':return mp.log(10)*(mp.mpf('2385.73')/t-mp.mpf('14.0184')+mp.mpf('.0152642')*t)-mp.log(101325)
  return -mp.log(mp.mpf('.01801528')*1000000*mp.mpf(str(H0)))-mp.mpf(str(zB))*(1/t-1/mp.mpf('278.15'))
 def free(t,v,a,Vtot):
  L=mw-v;G=Vtot-L*vl-a*va;nc=N-a
  pC=nc*RR*t/G;pI=ni*RR*t/G;pv=v*r*t/G
  sg=c*mp.log(t/tm);gv=c*t-t*sg
  hv=mp.mpf(str(CPV))*t+mp.mpf(str(OFF));sv=mp.mpf(str(CPV))*mp.log(t/tm)
  # Explicit Helmholtz (not U-T*S evaluation copied from model)
  gwater=hv-t*(sv-r*(ls(t)-mp.log(pr)))
  gas=ni*(gv-RR*t+RR*t*mp.log(pI/pr))+nc*(gv-RR*t+RR*t*mp.log(pC/pr))+v*(hv-t*sv-r*t+r*t*mp.log(pv/pr))
  sol=a*(gv-RR*t*(lk(t)+mp.log(pr))-ph*va+RR*t*(mp.log(a/L)-1))
  gauge=-t*RR*(N*mp.log(N/n)+ni*mp.log(ni/n))
  return gas+L*(gwater-pr*vl)+sol+gauge
 t,v,a,vol=[mp.mpf(str(x))for x in (z['T'],z['v'],z['D'],V)]
 err('independent Helmholtz F', (free(t,v,a,vol)-z['F'])/max(abs(z['F']),1.),2e-12)
 err('independent dF/dT=-S', (mp.diff(lambda x:free(x,v,a,vol),t)+z['S'])/max(abs(z['S']),1.),2e-12)
 err('independent dF/dV=-P', (mp.diff(lambda x:free(t,v,a,x),vol)+z['P'])/max(abs(z['P']),1.),2e-12)
 err('dF/dD chemical residual J/mol',mp.diff(lambda x:free(t,v,x,vol),a),4e-6)
 err('dF/dv chemical residual J/kg',mp.diff(lambda x:free(t,x,a,vol),v),4e-5)
 err('van t Hoff derivative',(R*t*t*mp.diff(lk,t)-z['dHsol'])/abs(z['dHsol']),2e-12)
def entropy_competitors(z,E,d,w,V,f,law,Va,PH,rng,n=18):
 lo,hi=m.LIMITS[law];N=z['N']
 for i in range(n):
  v=min(w*.999,z['v']*math.exp(float(rng.uniform(-1.5,1.5))))
  a=N*float(rng.uniform(.00001,.99999))
  def f0(t):return props(t,v,a,d,w,V,f,law,Va,PH)['U']-E
  if f0(lo)*f0(hi)>0:continue
  t=brentq(f0,lo,hi,xtol=1e-11);p=props(t,v,a,d,w,V,f,law,Va,PH)
  if a/(w-v)>.02 or p['P']>50000:continue
  excess=p['S']-z['S'];worst['max entropy competitor excess']=max(worst.get('max entropy competitor excess',-1e9),excess)
  check('sample entropy maximum',excess<1e-8*max(1.,abs(z['S'])))
def main():
 j=json.load(open(P/'results.json'));d,w,V,U=[j['stock'][k] for k in ('dry','water','V','U')]
 rng=np.random.default_rng(224)
 for file,h in j['sources'].items():check('source SHA',sha(D/file)==h)
 for x in j['cold']:
  a=np.load(D/x['file']);check('cold SHA',sha(D/x['file'])==x['sha'])
  for y in a['steps_y']:
   base=q.decode(y,V)
   for law in ('HD','Zheng'):
    z=m.decode(y,V,.89,law);check('exact Q218 cold parity',all(z[k]==base[k]for k in ('T','v','i','l','void','pd','pv','U','S','F')))
    check('no fictitious dissolved cold',z['D']==0 and z['gasC']==z['N']);compare(z,y[2],d,w,V,.89,law,m.VA,m.PH,False)
 for x in j['controls']+j['volumeAndReferenceSensitivity']:
  f=x['tag'];law=x['law'];Va=x.get('Va',m.VA);PH=x.get('PH',m.PH);z=x['closed'];E=x['E']
  compare(z,E,d,w,V,f,law,Va,PH)
  if f and 'isothermal'in x:
   check('isothermal distinct energy',x['isothermal']['U']!=E)
   check('spontaneous equilibrium entropy increases',x['deltaS']>0)
   thermo_mp(z,d,w,V,f,law,Va,PH);entropy_competitors(z,E,d,w,V,f,law,Va,PH,rng)
  elif not f:
   base=q.decode([d,w,E],V);now=m.decode([d,w,E],V,0.,law);check('exact zero tag warm parity',all(now[k]==base[k]for k in ('T','v','i','l','void','pd','pv','U','S','F')))
 # source law actual Q82 code for pure water curve, independent of copied parameters.
 q82=m.load('q224verify_q82','Q-82/low-pressure-carbon/model.py')
 for t in (278.19,280,290,300,308.08):
  err('source HD',(math.exp(logK(t,'HD'))-q82.HD(t,0.))/q82.HD(t,0.),3e-14)
  err('source Zheng',(math.exp(logK(t,'Zheng'))-q82.zheng(t,0.))/q82.zheng(t,0.),3e-14)
 # Independent published Berg & Vanderzee 1978 pure-water calorimetry
 # (Q34 evidence), -4720 +/-40 thermochemical cal/mol at298.15K.
 cal=-4720*4.184;unc=40*4.184
 berg=dict(T=298.15,measuredJmol=cal,uncJmol=unc,HD=energy_slope(298.15,'HD'),Zheng=energy_slope(298.15,'Zheng'))
 check('HD derivative agrees independent calorimetry',abs(berg['HD']-cal)<unc)
 check('Zheng slope not exact calorimetric match',abs(berg['Zheng']-cal)>unc)
 # exact Q218 no-tag for all prior controls including plateau and 310K.
 j0=json.load(open(D/'Q-218/results.json'))
 for x in j0['calorimetryControls']:
  E=x['state']['U'];s=q.decode([d,w,E],V);z=m.decode([d,w,E],V,0.,'Zheng')
  check('zero tag exact all Q218 phases',all(s[k]==z[k]for k in ('T','v','i','l','void','pd','pv','U','S','F')))
 # Held-out actual-like conditional states, bounded wet trace branch.
 nr=0
 for i in range(100):
  vv=float(10**rng.uniform(-3.,-1.6));ww=float(917*vv*rng.uniform(.4,.8))
  dd=float(rng.uniform(3000,35000)*(vv-ww/917)/(RD*310.));ff=float(rng.uniform(.05,.9));law=('HD','Zheng')[i%2]
  tt=float(rng.uniform(280.,307.))
  try:z=m.warm(tt,dd,ww,vv,ff,law)
  except ValueError:continue
  E=z['U'];old=np.array([dd,ww,E]);s=m.decode(old,vv,ff,law);check('heldout input immutable',np.array_equal(old,[dd,ww,E]))
  compare(s,E,dd,ww,vv,ff,law,m.VA,m.PH);err('heldout T inversion',s['T']-tt,1e-8)
  entropy_competitors(s,E,dd,ww,vv,ff,law,m.VA,m.PH,rng,8)
  if nr%10==0:thermo_mp(s,dd,ww,vv,ff,law,m.VA,m.PH)
  nr+=1
 check('heldout breadth',nr>=65)
 # genuine Q219 archive exact endpoints and step finite U plus tag conservation.
 for x in j['contacts']:
  check('contact source SHA',sha(D/x['file'])==x['sha']);a=json.load(open(D/x['file']))
  check('contact exact opening',x['E']==a['openingE'] and x['y']==a['openingY'])
  y=np.array(x['y']);e=x['E'];s=x['starting'];f=x['tag'];law=x['law']
  for h in x['meta']['history']:
   yy=np.array(h['y']);z=m.decode(yy,x['V'],f,law)
   err('contact finite U',h['E']+yy[2]-x['E']-x['y'][2],6e-8)
   err('contact exact heat ledger',yy[2]-y[2]-h['heat'],2e-9)
   check('contact fixed stocks',np.array_equal(yy[:2],y[:2]) and z['N']==s['N'])
   check('contact positive entropy',h['dS']>=-1e-7)
   compare(z,yy[2],yy[0],yy[1],x['V'],f,law,m.VA,m.PH,False)
   y=yy;e=h['E']
  if not f or 'cold_'in x['case']:check('exact Q219 contact parity',x['endingY']==a['endingY'] and x['endingE']==a['endingE'])
 for x in j['directContact']:
  a=np.load(D/'Q-208/mineral.npz');check('direct source',sha(D/'Q-208/mineral.npz')==x['sourceSHA']);z=x['closing']
  check('direct actual same-time stocks',np.array_equal(a['steps_y'][-1],x['openingY'])and np.array_equal(a['cap'],x['cap'])and np.array_equal(a['steps_T'][-1],x['sourceT']))
  err('direct finite energy',x['totalBefore']-x['totalAfter'],2e-7)
  err('direct heat pair',x['heatToPore']-x['heatFromSource'],2e-7)
  check('direct entropy gain',x['entropyGain']>0);compare(z,z['U'],d,w,V,x['tag'],x['law'],m.VA,m.PH)
 # fail-closed in mixed T / lower range, unphysical dry tag, temperature,
 # unsupported concentration and reference bounds, atomic input intact.
 guards=[]
 for y,f,law,va,ph,label in [
  ([d,w,q.melt(d,w,V,.5)['U']],.89,'HD',m.VA,m.PH,'mixed phase'),
  ([d,w,q.melt(d,w,V,.5)['U']],.89,'Zheng',m.VA,m.PH,'mixed phase Zheng'),
  ([d,w,q.at_equil(273.1,d,w,V)['U']],.89,'HD',m.VA,m.PH,'near freezing cold'),
  ([d,w,q.at_equil(275.,d,w,V)['U']],.89,'Zheng',m.VA,m.PH,'unsupported Zheng warm'),
  ([d,w,q.at_equil(310.,d,w,V)['U']],.89,'Zheng',m.VA,m.PH,'unsupported Zheng hot'),
  ([d,w,q.at_equil(180.,d,w,V)['U']],.89,'HD',m.VA,m.PH,'cold CO2'),
  ([d,w,U],1.,'HD',m.VA,m.PH,'physical CO2 mass'),
  ([d,w,U],-.01,'HD',m.VA,m.PH,'negative tag'),
  ([d,w,U],.89,'HD',40e-6,m.PH,'partial volume'),
  ([d,w,U],.89,'HD',m.VA,1e6,'pressure reference'),
  ([d,w,float('nan')],.89,'HD',m.VA,m.PH,'nonfinite U'),
  ([d,.01,q.at_equil(280.,d,.01,V)['U']],.89,'HD',m.VA,m.PH,'trace envelope')]:
  y=np.array(y);o=y.copy()
  try:m.decode(y,V,f,law,va,ph)
  except (ValueError,ArithmeticError)as ex:guards.append(dict(label=label,why=str(ex)));check('atomic unsupported reject',np.array_equal(y,o,equal_nan=True))
  else:raise AssertionError(('accepted unsupported',label))
 out=dict(status='PASS',checks=sum(counts.values()),groups=counts,worst=worst,heldOut=nr,guards=guards,independentCalorimetry=berg,modelSHA=sha(P/'model.py'),resultsSHA=sha(P/'results.json'))
 (P/'verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
