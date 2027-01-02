"""Same-Ls exploratory observed local pressure trend vs conditional global.
No fitting, no claim local Viking equals global loaded atmospheric pressure.
"""
from pathlib import Path
import sys,json,numpy as np
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q
def main():
 d=json.loads((P/'continue-index.json').read_text());previous=json.loads((P.parent/'Q-165/continue-index.json').read_text());p1=json.loads((P.parent/'Q-171/continue-index.json').read_text());r=[a for a in previous['comparisons'] if a['Ls']<10]+p1['comparisons']+json.loads((P.parent/'Q-177/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-183/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-189/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-195/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-203/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-209/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-215/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-221/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-227/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-233/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-239/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-245/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-251/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-257/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-263/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-278/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-280/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-289/continue-index.json').read_text())['comparisons']+json.loads((P.parent/'Q-296/continue-index.json').read_text())['comparisons']+d['comparisons'];by={a['sourceIndex']:a for a in r}
 raw=(P.parent/'Q-10/carbon/vl_avep.dat').read_text().splitlines();rows=[]
 # Complete 5-degree Ls support only: every actual Q105 end index in bin
 # must appear on this same continuous trajectory. Viking raw station
 # pressure median from same bins, old Q111 year 2 quality rule.
 for k in range(72):
  ix=np.flatnonzero((q.END>=5*k)&(q.END<5*(k+1)))
  if not len(ix)or not all(i in by for i in ix):continue
  model=[by[i]['corrected']['P']for i in ix];old=[by[i]['old']['P']for i in ix];sites={};coverage={}
  for site in ('VL1','VL2'):
   vals=[];rawCount=0;positiveCount=0;BBcount=0
   for line in raw:
    a=line.split()
    if len(a)>=17 and a[0]==site and int(a[1])==2 and 5*k<=float(a[2])<5*(k+1):
     rawCount+=1;positiveCount+=int(float(a[4])>0);BBcount+=int(a[16]=='BB')
     if a[16]=='BB' and 0<=float(a[15])<=.001 and float(a[4])>0:vals.append(float(a[4]))
   coverage[site]=dict(allYear2Rows=rawCount,positivePressureRows=positiveCount,BBRows=BBcount,qualityAccepted=len(vals),medianSuppressed=len(vals)<3)
   if len(vals)>=3:sites[site]=dict(n=len(vals),localMedian=float(np.median(vals)))
  rows.append(dict(LsRange=[5*k,5*(k+1)],macroCount=len(ix),correctedGlobalMedianPa=float(np.median(model)),oldGlobalMedianPa=float(np.median(old)),sites=sites,siteCoverage=coverage))
 # Relative changes referenced to first complete 5deg bin in each series;
 # no annual mean for corrected path or local/global absolute comparison.
 first=rows[0]
 firstNew=next((a for a in rows if a['LsRange'][0]>=50),None)
 for a in rows:
  for key in ('correctedGlobalMedianPa','oldGlobalMedianPa'):a[key+'RelativeFirstBin']=a[key]/first[key]-1.
  for site,v in a['sites'].items():
   if site in first['sites']:v['relativeFirstBin']=v['localMedian']/first['sites'][site]['localMedian']-1.
  if firstNew is not None and a['LsRange'][0]>=50:
   for key in ('correctedGlobalMedianPa','oldGlobalMedianPa'):a[key+'RelativeFirstNewBin']=a[key]/firstNew[key]-1.
   for site,v in a['sites'].items():
    if site in firstNew['sites']:v['relativeFirstNewBin']=v['localMedian']/firstNew['sites'][site]['localMedian']-1.
 out=dict(scope='same Ls complete 5-degree bins, year2 BB Viking local pressure median (native mbar), conditional global Pa separately; normalized changes from own first bin, no calibration or amplitude claim',rows=rows)
 (P/'observations.json').write_text(json.dumps(out,indent=2));print(out)
if __name__=='__main__':main()
