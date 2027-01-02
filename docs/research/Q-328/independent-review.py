#!/usr/bin/env python3
"""Independent numeric check of Q328. No integration, network or fitted parameters.
Run: python independent-review.py /path/to/repository [where Q17/Q75 are present]
Alternative: --model-root /path/to/separate/input if Q75 is elsewhere.
Text output only; frozen bins and source dates from the adjacent Q328 protocol.
"""
import numpy as np, json, math, hashlib,bisect,argparse
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__);p.add_argument('repository',type=Path);p.add_argument('--model-root',type=Path);args=p.parse_args()
src=(args.model_root or args.repository)/'docs/research/Q-75'
obs=args.repository/'docs/research/Q-17/observations'
out=Path(__file__).parent
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
for p,h in ((obs/'crism.json','15e4ba6262d8398b48d25a8b294280b36cd35f213a822e111e492d2cb3a95a14'),(obs/'crism-full-native.json','4b2adc5cd47567c8b96fcd60e45d6f6b2bd32a78454c510767b53063f209e984'),(out/'PROTOCOL.md','b819e5796f7d37982a989e786df19cbd4969556347a3b0e73708ea9519754afe'),(out/'pilorget-positive.json','c693064a6674cd99ade3246c93ba89d7b75f95a34d8b9a91d5807477e824c136')):
 assert sha(p)==h,(p,h)
assert sha(src/'nominal-series-manifest.json')=='2c6cffd50c00ec0809b67087d864fd00bb053b6f5bd8a8abcd7e61b5acc6f6cc'
m=json.loads((src/'nominal-series-manifest.json').read_text()); segs=[]
for x in m['chunks']:
 p=src/x['name']; assert sha(p)==x['sha']; d=np.load(p,allow_pickle=False);segs.append((d['Ls'],d['columns']))
Ls=np.concatenate([v[0] for v in segs]); Y=np.concatenate([v[1] for v in segs]);assert hashlib.sha256(Y.tobytes()).hexdigest()==m['arrays']['columns']['sha'];assert hashlib.sha256(Ls.tobytes()).hexdigest()==m['arrays']['Ls']['sha']
t=Ls.tolist(); assert len(t)==1374 and all(b>a for a,b in zip(t,t[1:]))
M=Y[:,73:109].T.tolist()
def ring(lat): return int((lat+90)//5)
def beforeAfter(a,b):
 i=bisect.bisect_left(t,a);j=bisect.bisect_right(t,b)
 return range(max(0,i-1),min(len(t),j+1))
def largest(a,b,j,padding=5):
 return max(M[j][k]for k in beforeAfter(a-padding,b+padding))
def passed(a,b,j,padding=5):
 i=M[j].index(max(M[j]));return t[i]<a and largest(a,b,j,padding)==0
for j in range(8):
 peak=M[j].index(max(M[j]));ends=[k for k in range(peak,len(t)) if M[j][k]>0]
 if ends[-1]>=len(t)-1:
  print('ring',j,'wrap')
 else: print('ring',j,'peakLs',round(t[peak],3),'kg',round(M[j][peak],3),'lastpos / first subsequent exact zero',round(t[ends[-1]],5),round(t[ends[-1]+1],5))
sites=json.loads((out/'pilorget-positive.json').read_text())['sites']
for s in sites:
 j=set([ring(s['lat']-.5),ring(s['lat']+.5)])
 ans=[]
 for q in s['points']:
  x=q['Ls'];nom=all(passed(x,x,k,0)for k in j);strict=all(passed(x,x,k,5)for k in j);ans.append((x,nom,strict,max(largest(x,x,k,5) for k in j)))
 print('site',s['name'],'ring(s)',j,'results',ans)
coarse=json.loads((obs/'crism.json').read_text())['rows']; native=json.loads((obs/'crism-full-native.json').read_text())['rows']
key=lambda r:(r['lat0'],r['lon0E'],r['Ls0'])
nstrong={key(r) for r in native if (r['pMean'] is not None and r['pMean']>=.5 and r['supportFraction']>=.05 and r['nSubcells']>=30)}
strong=[r for r in coarse if 150<=r['Ls0']<=260 and r['pMean'] is not None and r['pMean']>=.5 and r['supportFraction']>=.05 and r['nSubcells']>=30]
provisional=[r for r in strong if passed(r['Ls0'],r['Ls1'],ring(r['lat0']),0)];confirmed=[r for r in strong if passed(r['Ls0'],r['Ls1'],ring(r['lat0']),5)]
print('Q17 strong count',len(strong),'nominal zero',len(provisional),'expanded zero',len(confirmed),'native corroborated among expanded',sum(key(r) in nstrong for r in confirmed),'pairs',sum((r['lat0'],r['lon0E'],r['Ls0']+10) in set(map(key,confirmed))for r in confirmed))
print('Q17 nominal witness',[(key(r),largest(r['Ls0'],r['Ls1'],ring(r['lat0']),5),r['pMean'])for r in provisional])
weights=[math.sin(math.radians(-90+(k+1)*5))-math.sin(math.radians(-90+k*5)) for k in (6,7)]
reg=np.average(np.array(M)[[6,7]],axis=0,weights=weights)
imax=int(reg.argmax());print('HEND belt peak',reg[imax],t[imax])
for L in (135,145):
 i=int(np.argmin(abs(Ls-L)));days=np.arange(len(t));dist=abs((days-i+len(t)//2)%len(t)-len(t)//2);win=dist<10*1374/686.98
 print('HEND',L,reg[win].mean(),reg[win].min(),reg[win].max(),*[min(np.array(M)[k][win])for k in (6,7)])
