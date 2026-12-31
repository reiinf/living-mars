"""Finite energy screen, equilibrium in the existing connected network only."""
import model as x
import json,math,numpy as np
from scipy.optimize import brentq
j=json.load(open(x.D/'Q-248/results.json'));out=[]
for s in j['cases']:
 def energy(T):
  states=[x.q.at_equil(T,a['d'],a['w'],a['V'])for a in (s['pore'],s['receiver'])]
  return sum(a['U'] for a in states)+s['receiver']['C']*T+sum(c*x.h(T)for c in s['soilC'])+sum(s['sourceC'])*T
 U0=s['pore']['U']+s['receiver']['U']+sum(c*x.h(t)for c,t in zip(s['soilC'],s['soilT']))+sum(c*t for c,t in zip(s['sourceC'],s['sourceT']))
 Tm=x.q.melt(s['pore']['d'],s['pore']['w'],s['pore']['V'],0.)['T']
 delta=energy(Tm)-U0;hot=energy(310.)-U0
 t=brentq(lambda T:energy(T)-U0,x.q.LO,310.,xtol=1e-10)if hot>=0 else None
 if t is not None:assert abs(energy(t)-U0)<1e-5
 out.append(dict(case=s['name'],U0=U0,deficitAtPoreOnsetCommonT=delta,deficitAt310=hot,equilibriumT=t,
  note='common T screen only; does not exclude transient local melt'))
src=json.load(open(x.D/'Q-208/results-mineral.json'))['source'];K=float(np.load(x.D/'Q-188/large_hot.npz')['K'][0,0]);kp=.30554992981286594
rr=[dict(index=i,sourceContactR=1/src['connect'],soilSeriesR=(i+1)/K,poreR=1/kp,totalR=1/src['connect']+(i+1)/K+1/kp)for i in [0,2,4]]
res=dict(commonT=out,resistances=rr,sourceNodeInternalTime=src['cap'][0]/src['internal'],sourceNodeContactTime=src['cap'][0]/src['connect'],sourceWholeContactTime=sum(src['cap'])/src['connect'],
 dryFaceTime=40000/K,latentMinimumTimeAt310Receiver=(x.q.melt(j['cases'][0]['pore']['d'],j['cases'][0]['pore']['w'],j['cases'][0]['pore']['V'],1.)['U']-x.q.melt(j['cases'][0]['pore']['d'],j['cases'][0]['pore']['w'],j['cases'][0]['pore']['V'],0.)['U'])/(kp*(310.-273.15)))
json.dump(res,open(x.P/'bounds.json','w'),indent=2);print(res)
