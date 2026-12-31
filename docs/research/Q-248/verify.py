"""Independent finite source debit and receiver phase inversion."""
import model as x
import math,json,numpy as np
from scipy.optimize import brentq
j=json.load(open(x.P/'results.json'));q=x.q;n=0;worst=0.;leastS=1e300
def ck(v):
 global n
 assert v
 n+=1
# independent receiver equilibrium: solve gas saturation in p-space and
# recover v from water-volume conservation. All tested target T near 273+
# receiver may be all vapor or condensed; determine branch independently.
def recv(b,T):
 d,w,V,C=[b[k]for k in ('d','w','V','C')]
 def test(F):
  vi=(1-F)*q.VI+F*q.VL;ls=(1-F)*q.log_sat(T,'ice')+F*q.log_sat(T,'liquid')
  vg0=V-w*vi
  def wp(pv):
   v=pv*vg0/(q.RV*T-pv*vi);G=vg0+v*vi;pd=d*q.R*T/G;return v,G,pd
  maxp=w*q.RV*T/V
  def f(pv):
   v,G,pd=wp(pv)
   return math.log(pv)-ls-(pd+pv-q.PR)*vi/(q.RV*T)
  if not w:v=0.
  elif f(maxp)<=0:v=w
  else:v=wp(brentq(f,1e-100,maxp,xtol=1e-12,rtol=9e-16))[0]
  return q.state_fixed(T,d,w,V,v,(1-F)*(w-v),F*(w-v))
 aa,bb=test(0),test(1)
 if aa['v']==bb['v']==w:st=aa
 elif q.phase_delta(T,aa['P'])>=0:st=aa
 elif q.phase_delta(T,bb['P'])<=0:st=bb
 else:st=test(brentq(lambda f:q.phase_delta(T,test(f)['P']),0,1,xtol=1e-12))
 return st['U']+C*T,st['S']+C*math.log(T/q.TM)
sc={s['name']:s for s in j['cases']};tt={t['label']+':'+str(t['tag']):t for t in j['targets']}
# Independent source weight construction: equal source node capacities,
# split a finite leading/trailing capacity in discrete sequential order.
def debit(C,Ts,T,f,pol):
 remaining=f*sum(C);answer=0.;entropy=0.;inds=range(len(C))if pol=='front'else reversed(range(len(C)))
 if pol=='uniform':
  C=[a*f for a in C];return math.fsum(ci*(ti-T)for ci,ti in zip(C,Ts)),math.fsum(ci*math.log(T/ti)for ci,ti in zip(C,Ts))
 for k in inds:
  use=min(C[k],remaining);remaining-=use;answer+=use*(Ts[k]-T);entropy+=use*math.log(T/Ts[k])
 return answer,entropy
for t in j['targets']:
 a=sc['genesis']['pore'];y=[a['d'],a['w'],t['U']]
 if t['label']=='necessary-cold-bound-not-onset':
  ck(t['l']==0 and abs(q.phase_delta(t['T'],t['P'])-x.m.RU*t['T']*x.m.TRACE)<1e-7)
 else:
  z=q.decode(y,a['V'])if t['tag']==0 else x.m.decode(y,a['V'],t['tag'])
  ck(abs(z['T']-t['T'])<1e-7);ck(abs(z['l']-t['l'])<1e-7)
  if t['tag']==.89:ck(t['l']>0 and t['i']==0 and t['T']>=x.m.TMIN)
cache={};seen=set()
for row in j['map']:
 r=dict(zip(j['mapKeys'],row));s=sc[r['case']];t=tt[r['target']];T=t['T'];C=s['sourceC'];Ts=s['sourceT'];a=s['pore'];b=s['receiver']
 if s['name'] not in seen:ck(x.sha(x.D/s['archive'])==s['sha']);seen.add(s['name'])
 key=(s['name'],T)
 if key not in cache:
  qb,sb=recv(b,T);b0,sb0=recv(b,x.g.phase(x.g.Bank(*(b[k]for k in ('d','w','U','V','C'))))['T']);z0=q.decode([a['d'],a['w'],a['U']],a['V']);cache[key]=qb,sb,sb0,z0
 qb,sb,sb0,z0=cache[key]
 A=t['U']-a['U'];B=qb-b['U'];G=math.fsum(ci*(T-ti)for ci,ti in zip(s['soilC'][:r['nsoil']],s['soilT'][:r['nsoil']]))
 need=A+r['r']*B+G
 ck(abs(A-r['A'])<1e-8);ck(abs(B-r['B'])<1e-6);ck(abs(G-r['G'])<1e-8);ck(abs(need-r['heatNeed'])<1e-6)
 available,_=debit(C,Ts,T,1.,'uniform');ck(abs(available-r['fullHeatAvailable'])<1e-7)
 ck(abs(available-need-r['margin'])<1e-6)
 ck(abs((available-A-G)/B-r['maxReceiverFractionUniformAll'])<1e-9)
 ck(abs(r['maxReceiverFractionUniformAll']*b['C']-r['maxReceiverC'])<1e-5)
 for pol,key in [('uniform','minUniformAccess'),('front','minFrontAccess'),('back','minBackAccess')]:
  f=r[key]
  if f is None:
   # independent piecewise maximum at all source node boundaries.
   ck(max(debit(C,Ts,T,h,pol)[0]for h in np.linspace(0,1,max(2,len(C)+1)))<need+1e-7)
  else:
   got,ds=debit(C,Ts,T,f,pol);er=abs(got-need);worst=max(worst,er)
   ck(er<1e-6);ck(0<=f<=1)
   if f>1e-8:ck(debit(C,Ts,T,f-1e-8,pol)[0]<need+1e-7)
   # Total closed finite-system energy and entropy, including uncontacted part
   # (unchanged) and whole receiving subset. No invented heater.
   dS=t['S']-z0['S']+r['r']*(sb-sb0)+math.fsum(ci*math.log(T/ti)for ci,ti in zip(s['soilC'][:r['nsoil']],s['soilT'][:r['nsoil']]))+ds
   leastS=min(leastS,dS);ck(dS>=-1e-6)
 if C:
  ct=sum(C);tr=r['minUniformSourceT'];ck(abs(ct*(tr-T)-need)<1e-6)
  ck(abs(ct*(tr-x.TREF)-r['minInitialSourceExcess'])<1e-6)
 else:ck(r['minUniformSourceT'] is None)
for a in j['actualPaths']:
 ck(abs(a['sourceInitialExcess']-a['delivered']-a['sourceRemainingExcess'])<1e-8)
 ck(a['peakPoreU']<tt['onset:0.0']['U'])
 ck(a['endGainFractionOfDelivered']<a['initialIdealOnsetFractionOfDelivered'])
for r in j['contactChecks']:ck(r['separateDeficit']>0)
result=dict(checks=n,maxThresholdEnergyResidual=worst,minThresholdEntropyGain=leastS,rows=len(j['map']),strictHighTagNoMixed=True)
json.dump(result,open(x.P/'verification.json','w'),indent=2);print(result)
