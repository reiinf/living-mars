#!/usr/bin/env python3
"""Independent static audit of committed sidecars against exact Q196 fixture; no browser physics."""
from pathlib import Path
import hashlib,gzip,json,math,sys
here=Path(__file__).parent;root=here.parents[2];fixture=Path(sys.argv[1]) if len(sys.argv)>1 else here/'fixture';base=Path(sys.argv[2]) if len(sys.argv)>2 else here.parent/'Q-196/chrome-fixture'
sha=lambda x:hashlib.sha256(x).hexdigest();DAY=86400000;checks=0
def ck(ok,msg):
 global checks
 if not ok:raise AssertionError(msg)
 checks+=1
def read(p):return json.loads(p.read_bytes())
def load_bundle(directory,d):
 b=(directory/d['href']).read_bytes();ck(len(b)==d['bytes'] and sha(b)==d['sha256'],'compressed');raw=gzip.decompress(b);ck(len(raw)==d['rawBytes'] and sha(raw)==d['rawSha256'],'raw');return json.loads(raw)
m=read(base/'manifest.json');r=read(fixture/'manifest.json');ck(r['snapshotManifestSha256']==sha((base/'manifest.json').read_bytes()) and r['identitySha256']==m['identitySha256'] and r['producerRuntime']==m['producerRuntime'] and r['coverage']==m['coverage'],'exact edition')
for f,h in r['sourceFiles']:ck(sha((root/f).read_bytes())==h,'source hash '+f)
records={}
for t in m['tiers']:
 for d in t['chunks']:
  for x in load_bundle(base,d)['records']:
   old=records.get(x['modelMs']);ck(old is None or old==x,'Q196 overlap');records[x['modelMs']]=x
seen={};epoch=m['coverage']['startModelMs'];p=-math.inf
for d in r['chunks']:
 b=load_bundle(fixture,d);ck(d['href']=='chunks/'+d['sha256']+'.json.gz' and b['schema']=='living-mars-rollup-chunk-v1' and b['identitySha256']==r['identitySha256'] and len(b['rows'])==d['count'],'sidecar descriptor')
 ck(b['rows'][0]['modelMs']==d['startModelMs'] and b['rows'][-1]['modelMs']==d['endModelMs'] and d['count']<=24 and d['rawBytes']<=768*1024,'sidecar bounds')
 for x in b['rows']:
  t=x['modelMs'];ck(t>p and t in records and x['utcMs']==records[t]['utcMs'],'exact cursor');p=t;seen[t]=x;rec=records[t]['s'];iv=x['interval'];ck(iv['end']==t and iv['utcEnd']==x['utcMs'] and iv['start']>=epoch and iv['modelMs']==t-iv['start'],'interval endpoints')
  # Actual published coincident earlier endpoints independently agree; missing ones checked by producer canonical browser.
  if iv['start'] in records:
   a=records[iv['start']]['s'];ck(iv['global']==dict(temp=rec['temp']-a['temp'],pressure=rec['pressure']-a['pressure'],oxygen=rec['oxygenMbar']-a['oxygenMbar']),'coincident global deltas')
  if iv['modelMs']:
   full=(iv['end']-epoch)//DAY-math.ceil((iv['start']-epoch)/DAY);ck(iv['water']['fullSteps']==full,'full days')
   for j,c in enumerate(iv['water']['columns']):
    for key in ['ice','liquid','vapor']:
     p0=c['phases'][key];ck(p0['end']==rec['hydrology']['sites'][j][key] and p0['min']>=0 and p0['min']<=p0['start']<=p0['max'] and p0['min']<=p0['end']<=p0['max'] and iv['start']<=p0['maxAt']<=t,'phase bounds')
    sums={k:0 for k in c['flows']}
    for age in range(math.ceil((iv['start']-epoch)/DAY),(iv['end']-epoch)//DAY):
     q=records[epoch+age*DAY]['s']['hydrology']['sites'][j]['flows'];sums={k:sums[k]+q[k] for k in sums}
    ck(sums==c['flows'],'gross sum of actual published daily ledgers')
  for span in (7,30):
   for j,w in enumerate(x['windows'][str(span)]):
    start=max(epoch,t-span*DAY);expected=[start]+list(range(epoch+((start-epoch)//DAY+1)*DAY,t,DAY));expected += [t] if expected[-1]!=t else []
    ck(w['start']==start and w['end']==t and [z['ms'] for z in w['rows']]==expected,'exact surface window grid')
    for z in w['rows']:
     rd=z['reading'];ck(rd['limit']==w['limit'] and abs(rd['pore']+rd['outside']-rd['liquid'])<=1e-9 and 0<=rd['coverage']<=1 and rd['areaCm2']==rd['coverage']*10000,'surface stock and coverage')
     if z['ms'] in records:
      col=records[z['ms']]['s']['hydrology']['sites'][j];d=col['diagnostics'];ck([rd['liquid'],rd['pore'],rd['outside'],rd['coverage']]==[col['liquid'],d['poreRetainedKgM2'],d['exposedLiquidKgM2'],d['coverage']],'coincident published surface row')
ck(set(seen)==set(records) and len(seen)==r['count'],'complete cursor coverage');print(json.dumps({'checks':checks,'records':len(seen),'chunks':len(r['chunks']),'status':'pass'},ensure_ascii=False))
