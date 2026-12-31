"""Independent simultaneous equations, thresholds and sources. No publication."""
import model as x
import json,math
from scipy.optimize import root
import numpy as np
d,w,V,U=x.stock();R=x.R;T=x.T0;K0=x.hd(T)[0];m=x.m;q=x.q
j=json.load(open(x.P/'results.json'));n=0;worst=0.;therm=0.
def ck(a): 
 global n
 assert a
 n+=1
# Different solve: all three chemical affinities at once in log variables.
def residual(z,tag,F,law):
 t=z[0];v=math.exp(z[1]);b=math.exp(z[2]);A=b*F*(w-v)
 nt=d/m.MD;N=tag*nt;G=V-(w-v)*((1-F)*x.VI+F*x.VL)-A*x.VA
 pc=(N-A)*R*t/G;pv=v*x.Rv*t/G;P=pc+(nt-N)*R*t/G+pv
 if min(pc,pv,G)<=0:return np.array([1e4,1e4,1e4])
 K,_=law(t)
 return np.array([math.log(pv)-q.log_sat(t,'ice')-(P-x.PR)*x.VI/(x.Rv*t),
   (q.phase_delta(t,P)-R*t*b)/(R*t),
   math.log(b/(K*pc))+(P-x.PH)*x.VA/(R*t)])
for e in j['branch']:
 tag,F=e['tag'],e['F'];law=x.LAWS[e['law']]
 z=x.coexist(d,w,V,tag,F,law);b=z['incipientMolality']if F==0 else z['molality']
 r=root(residual,[z['T']+.0001,math.log(z['v']*1.001),math.log(b*.999)],args=(tag,F,law),tol=1e-10)
 err=max(abs(residual(r.x,tag,F,law)));worst=max(worst,err)
 ck(err<1e-9);ck(abs(r.x[0]-z['T'])<1e-8)
 ck(abs(math.exp(r.x[2])-b)<1e-9)
 ck(abs(z['T']-e['T'])<1e-9)
 if F:
  # thermodynamic identity F+TS=U plus fixed-partition dF/dT=-S
  A=z['D'];v=z['v'];t=z['T']
  def free(t):
   K,k=law(t);K0,k0=x.hd(t);s=m.fixed(t,d,w,V,tag,F,A,v)
   return s['F']-A*R*t*math.log(K/K0)
  derivative=(free(t+.001)-free(t-.001))/.002
  er=abs(derivative+z['S']);therm=max(therm,er)
  ck(er<.003);ck(abs(z['U']-z['F']-t*z['S'])<1e-7)
  ck(abs(z['D']+z['gasC']-z['N'])<1e-14)
  ck(abs(z['i']+z['l']+z['v']-w)<1e-14)
 if e['law']=='HD':
  old=m.coexist(d,w,V,tag,F,diagnostic=True)
  ck(abs(old['T']-z['T'])<1e-9);ck(abs(old['U']-z['U'])<1e-7)
  ck(abs(old['S']-z['S'])<1e-7)
  if z['T']<T:
   try:s=x.strict_decode([d,w,z['U']],V,tag)
   except ValueError:pass
   else:ck(s['l']==0)
for a in j['thresholds']:
 tag,F=a['tag'],a['F'];K=a['Kcrit']
 if K is None:
  H=100*K0
  # all-carbon finite bound independently: chemical affinity at hypothetical D=N > 0.
  A=tag*d/m.MD;v=a['v'];G=V-(w-v)*((1-F)*x.VI+F*x.VL)-A*x.VA
  P=((d/m.MD-A)*R+v*x.Rv)*T/G
  ck(q.phase_delta(T,P)>R*T*A/(F*(w-v)))
 else:
  def L(k):return lambda T:(k,0.)
  for mul in [.99,1.,1.01]:
   z=x.generic(T,d,w,V,tag,F,L(K*mul));af=z['iceToLiquidChemicalDifference']
   ck(af>0 if mul<1 else af<0 if mul>1 else abs(af)<1e-7)
for name,law in x.LAWS.items():
 for t in [273.12,273.15,273.16]:
  k,s=law(t);num=(math.log(law(t+.0001)[0])-math.log(law(t-.0001)[0]))/.0002
  ck(abs(num-s)<5e-9)
# Comparison to published DS03 table at 1 bar: approximate pure gas low-P fugacity.
p=1.;t=T;phi=1+p*(.0047586835-3.3569963e-6*t-1.3179396/(t-150))+p*p*(-3.8389101e-6+.0022815104/t)
pred=x.ds(t,p)[0]*1e5*p*phi*(1-math.exp(q.log_sat(t,'liquid'))/(1e5*p));ck(abs(pred-.0693)<.00015)
# independent mass percent conversion using kg/kg-water and molar mass
for row in j['morgan']:
 b=(row['massPercent']/100)/(.0440095*(1-row['massPercent']/100));ck(abs(b-row['b'])<1e-14)
 ck(abs(b/(row['cmHg']*1333.22387415)-row['apparentK'])<1e-17)
result=dict(checks=n,maxSimultaneousResidual=worst,maxFreeEnergyDerivativeResidual_JperK=therm,DS03Table1barPredicted=pred,strictDecoderIsQ230=x.strict_decode is m.decode)
json.dump(result,open(x.P/'verification.json','w'),indent=2);print(result)
