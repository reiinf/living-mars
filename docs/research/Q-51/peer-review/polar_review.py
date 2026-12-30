"""Read-only independent Q51 check of geometry, published optical arithmetic and archived energy."""
from pathlib import Path
import math,hashlib,json
import numpy as np
P=Path(__file__).resolve().parents[2]/'Q-51'
r=json.loads((P/'results.json').read_text());f=json.loads((P/'forcing.json').read_text())
N=0;worst={}
def check(a,k):
 global N
 N+=1
 if not a:raise AssertionError(k)
def eq(x,y,t,k):
 worst[k]=max(abs(x-y),worst.get(k,0));check(abs(x-y)<=t,(k,x,y,t))
for path,h in r['inputs'].items():
 check(hashlib.sha256((P.parent/path).read_bytes()).hexdigest()==h,path)
check(len(f['rows'])==687 and f['stepSeconds']==86400,'model orbit year')
# Independent direct daily quadrature of solar hour angle, no acos analytic expression.
hour=(np.arange(2880)+.5)*2*np.pi/2880
for row in f['rows'][::7]:
 ls=math.radians(row['ls']);e=.0934;nu=ls-math.radians(251)
 S=586.2*((1+e*math.cos(nu))/(1-e*e))**2;decl=math.asin(math.sin(math.radians(25.2))*math.sin(ls))
 for lat in [80,85,87]:
  x=math.sin(math.radians(lat))*math.sin(decl)+math.cos(math.radians(lat))*math.cos(decl)*np.cos(hour)
  v=S*float(np.maximum(0,x).mean());eq(v,row['toa'+str(lat)],.0001,'daily TOA quadrature')
o=r['optical'];Ncond=(800/917)/(4*math.pi/3*(26.7e-6)**3);h=1.53/(math.pi*(26.7e-6)**2*Ncond*2.5)
eq(h,o['denseDepthM'],1e-16,'Brown Eq2 dense thickness');eq(h*800,o['columnAtPointBKgM2'],1e-15,'Brown Eq2 mass')
M=sum(1.5e12*frac*dex/.197*h*800 for frac,dex in [(.688,.117),(.315,-.080)])
eq(M,o['reconstructedNetKg'],1e-4,'Brown net kg');eq(1.35e9,o['printedTableNetKg'],1e-4,'Table2 net kg');eq(.64e9*54,o['printedTextNetKg'],1e-4,'text net kg')
for q in r['cases']:
 if 'rejected' in q:continue
 eq(q['inputPositiveJm2']+q['inputNegativeJm2'],q['inputNetJm2'],.02,'finite boundary energy')
 check(q['peakLiquidKgM2']>=q['finalLiquidKgM2']>=0.,'phase positivity')
 check(q['peakLiquidKgM2']<=q['initialWaterKgM2'],'finite ice')
 check(abs(q['energyResidualJm2'])<.01,'energy ledger')
 check(q['maxBottomCellTK']<=310 and q['minSurfaceCellTK']>=155.,'phase domain')
 check(q['peakMeltFrontCellBottomM']<=q['depthM'],'front inside stock')
 for x in q['records']:
  check(0<=x[2]<=q['initialWaterKgM2'],'record phase mass')
print(N,worst)
(HERE:=Path(__file__).resolve().parent/'polar-review.json').write_text(json.dumps(dict(checks=N,worst=worst,brownAdditionalContradiction={'sourcePreprintDepositedTotalKg':5.15e9,'tableRateTimes54Kg':.079e9*54,'differenceKg':5.15e9-.079e9*54}),indent=2,sort_keys=True)+'\n')
