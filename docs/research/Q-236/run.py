import model as x
import json,math
from scipy.optimize import brentq
import numpy as np
d,w,V,U=x.stock();T=x.T0;K0=x.hd(T)[0]
out=dict(stock=dict(d=d,w=w,V=V,U=U),T=T,lawAtT0={},morgan=x.morgan(),thresholds=[],branch=[],stress=[],strictRejects=[])
for name,law in x.LAWS.items():
 K,k=law(T);out['lawAtT0'][name]=dict(K=K,relativeHD=K/K0,dlnKdT=k,deltaH=x.R*T*T*k)
for a in [.05,.1,.2,.3,.5,.89]:
 for F in np.linspace(0,1,11):
  F=float(F);s=x.threshold(T,d,w,V,a,F);s.update(tag=a,F=F,relativeHD=s['Kcrit']/K0 if s['Kcrit'] else None)
  out['thresholds'].append(s)
  for n,l in x.LAWS.items():
   z=x.coexist(d,w,V,a,F,l)
   assert max(abs(z['iceToLiquidChemicalDifference']),abs(z.get('muCarbonNormalized') or 0))<1e-6
   out['branch'].append(dict(tag=a,F=F,law=n,T=z['T'],pC=z['pC'],D=z.get('D',0),U=z['U'],S=z['S'],belowHD=z['T']<T))
   if n=='HD' and z['T']<T:
    try:s=x.strict_decode([d,w,z['U']],V,a)
    except ValueError as ex:out['strictRejects'].append(dict(tag=a,F=F,reason=str(ex)))
    else:assert s['l']==0
for ratio in [.25,.270,.28,.40,.75,.78,.7856,.79,.80,.85,.90,1.,1.1,1.2]:
 for a in [.1,.2,.3,.5,.89]:
  def L(t):
   K,k=x.hd(t);return ratio*K,k
  fs=np.linspace(0,1,17);af=[x.generic(T,d,w,V,a,float(f),L)['iceToLiquidChemicalDifference']for f in fs]
  assert min(np.diff(af))>-1e-7
  frac=None if af[-1]<0 else 0. if af[0]>=0 else brentq(lambda F:x.generic(T,d,w,V,a,F,L)['iceToLiquidChemicalDifference'],0,1,xtol=1e-13)
  out['stress'].append(dict(tag=a,ratio=ratio,minF=frac,affinity0=af[0],affinity1=af[-1]))
# slope conditional explicit envelope, not confidence interval
out['temperatureSensitivity']={'deltaT':-.03,'deltaHRange_Jmol':[-40000,-10000],
 'KratioRange':[math.exp(h/x.R*(1/T-1/(T-.03)))for h in [-10000,-40000]]}
# Conditional mixed-reference source minimum, NO data uncertainty assigned
out['note']='All branches are diagnostic; Q230 strict decoder unchanged. Ratios are stress scenarios, not probability or true empirical bounds.'
json.dump(out,open(x.P/'results.json','w'),indent=2,allow_nan=False)
print('threshold',len(out['thresholds']),'conditional branch',len(out['branch']),'strict rejects',len(out['strictRejects']),'stress',len(out['stress']))
