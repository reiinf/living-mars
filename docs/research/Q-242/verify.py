"""Simultaneous independent chemical potentials, calorimetry, finite stocks."""
import model as x
import math,json,numpy as np
from scipy.optimize import root
P=x.P;m=x.m;q=x.q;R=x.R;Rv=x.Rv
j=json.load(open(P/'results.json'));n=0;worst=0.;maxU=0.;maxS=0.;maxChemical=0.
def ck(v):
 global n
 assert v
 n+=1
# Different variables: T,v,b for coexistence, and T,v,b,F for U-inverse.
def calc(T,v,b,F,a,tag,beta,law):
 d,w,V,C=[a[k]for k in ('d','w','V','C')];nt=d/m.MD;N=tag*nt
 I=(1-F)*(w-v);L=F*(w-v);Ai=I*beta*b;Al=L*b;A=Ai+Al;G=V-I*x.VI-L*x.VL-A*x.VA
 pc=(N-A)*R*T/G;pi=(nt-N)*R*T/G;pv=v*Rv*T/G;pp=pc+pi+pv
 K,k=law(T);U=d*q.CV*T+v*(q.old.hv(T)-Rv*T)+I*(q.old.hc(T,'ice')-x.PR*x.VI)+L*(q.old.hc(T,'liquid')-x.PR*x.VL)+A*(R*T*T*k+R*T-x.PH*x.VA)+C*T
 sr=m.CPM*math.log(T/x.TM);S=(nt-N)*(sr-R*math.log(pi/x.PR))+(N-A)*(sr-R*math.log(pc/x.PR))+v*q.s_v(T,pv)+I*q.s_c(T,'ice')+L*q.s_c(T,'liquid')-x.c.mixing0(nt,N)+C*math.log(T/x.TM)
 # Equivalent phase-dependent entropy; substitute equilibrium if b>0,
 # using general free-energy expression (not model.fixed).
 if Al:S+=Al*(sr+R*math.log(K*x.PR/b)+R*T*k+R)
 if Ai:S+=Ai*(sr+R*math.log((K*beta)*x.PR/(beta*b))+R*T*k+R)
 ri=math.log(pv)-q.log_sat(T,'ice')-(pp-x.PR)*x.VI/(Rv*T)+m.MW*beta*b
 rl=math.log(pv)-q.log_sat(T,'liquid')-(pp-x.PR)*x.VL/(Rv*T)+m.MW*b
 rc=math.log(b/K/pc)+(pp-x.PH)*x.VA/(R*T)
 return np.array([ri,rl,rc]),U,S,pp,A,G
for row in j['scenarios']:
 a,tag=row['a'],row['tag'];law=x.LAWS[row['law']];beta=x.BETAS[row['betaName']]
 for key in ('opening','complete','state'):
  z=row[key]
  if z is None:continue
  t,v,b,F=z['T'],z['v'],z['molalityL'],z['F']
  res,U,S,p,A,G=calc(t,v,b,F,a,tag,beta,law)
  maxU=max(maxU,abs(U-z['U']));maxS=max(maxS,abs(S-z['S']))
  ck(abs(U-z['U'])<1e-6);ck(abs(S-z['S'])<1e-7);ck(abs(A-z['D'])<1e-13)
  ck(abs(z['i']+z['l']+v-a['w'])<1e-13);ck(abs(z['D']+z['gasC']-z['N'])<1e-14)
  ck(abs(z['Ai']+z['Al']-z['D'])<1e-14);ck(abs(G-z['void'])<1e-13)
  ck(abs(p-z['P'])<1e-7);ck(abs(res[2])<1e-9)
  if F==0:ck(abs(res[0])<1e-9)
  elif F==1:ck(abs(res[1])<1e-9)
  else:ck(max(abs(res))<1e-9)
  if key!='state' or 0<F<1:
   def fun(y):
    try:return calc(y[0],math.exp(y[1]),math.exp(y[2]),F,a,tag,beta,law)[0]
    except (ValueError,OverflowError):return np.array([1e4,1e4,1e4])
   y=root(fun,[t+.0001,math.log(v*1.001),math.log(b*.999)],tol=1e-10)
   err=max(abs(fun(y.x)));worst=max(worst,err)
   ck(err<1e-9);ck(abs(y.x[0]-t)<1e-8)
  if key=='state':ck(abs(z['U']-a['U'])<1e-6)
  elif beta==0:
   p0=x.x.coexist(a['d'],a['w'],a['V'],tag,F,law)
   ck(abs(z['T']-p0['T'])<1e-9);ck(abs(z['U']-a['C']*t-p0['U'])<1e-6)
 # Common-T contact at thresholds: no transport, receiver inventory accounted once.
 if row['b']:
  b=row['b']
  for key,dkey in [('opening','contactOnsetDeficit'),('complete','contactCompleteDeficit')]:
   z=row[key];T=z['T'];ww=b['w']+b.get('frost',0.);VV=b['V']+b.get('frost',0.)/917.
   # All receiving water is vapor at near triple; independent verify.
   pv=ww*Rv*T/VV;pp=b['d']*q.R*T/VV+pv
   ck(math.log(pv)<q.log_sat(T,'liquid')+(pp-x.PR)*x.VL/(Rv*T))
   UB=b['d']*q.CV*T+ww*(q.old.hv(T)-Rv*T)+b['C']*T
   ck(abs(z['U']+UB-a['U']-b['U']-row[dkey])<1e-6)
   ck(row[dkey]>0)
 # Latent portion left at conserved current stock and heat
 ck(row['fullPhaseEnergy']>0);ck(0<=row['remainingPhaseEnergy']<=row['fullPhaseEnergy'])
for v in j['tagBounds'].values():ck(v['min']<=v['netN']<=v['max']);ck(v['grossIn']>=0 and v['grossOut']>=0)
# Strict Q230 decode unchanged and actual cold positive tag still exact as Q224.
a=x.coldstock();y=[a['d'],a['w'],a['U']];ck(x.x.strict_decode(y,a['V'],.89)==x.c.decode(y,a['V'],.89))
result=dict(checks=n,maxSimultaneousResidual=worst,maxEnergyResidual=maxU,maxEntropyResidual=maxS,accepted=len(j['scenarios']),rejected=len(j['rejects']))
json.dump(result,open(P/'verification.json','w'),indent=2);print(result)
