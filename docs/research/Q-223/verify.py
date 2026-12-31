#!/usr/bin/env python3
"""Independent compact evidence checks, optional actual complete preview inventory."""
from pathlib import Path as P
import gzip,hashlib,json,sys,ast
H=P(__file__).resolve().parent;checks=0
def must(x,label):
 global checks;checks+=1
 if not x:raise AssertionError(label)
def sha(b):return hashlib.sha256(b).hexdigest()
def pack(x):return (json.dumps(x,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
def read(p):return json.loads(p.read_bytes())
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
a=gz(H/'assembly.json.gz');b=gz(H/'browser-verification.json.gz');u=read(H/'unit-verification.json')
must(a['status']=='PASS' and len(a['reports'])==8,'eight actual generations');must(u['status']=='PASS' and u['checks']>=133 and u['tileChecks']>=7,'independent cache unit tests');must(u['actualGlobeFiles']==40 and u['actualGlobeCompressedBytes']==8912548 and u['globe']['gets']==40 and u['globe']['evictions']==0,'entire exact globe compressed fit')
prior={x['id']:x['records'] for x in gz(H.parent/'Q-210/record-hashes.json.gz')};r=a['reports'];identity=r[0]['raw']['identity'];must([x['record']['records'] for x in r]==[792,822,852,882,912,942,972,1002],'frame counts')
for i,x in enumerate(r):
 raw=x['raw'];prod=x['producer'];d=x['record'];must(x['generation']==i+1 and raw['identity']==identity==prod['identity'],'one IX');must(d['manifestSha256']==raw['manifestSha256']==prod['manifestSha256'],'actual manifest');must(prod['stats']['frames']==d['records']==prod['rollups']['frames'],'exact record+rollup count');must(prod['stats']['publishedSeedStatus']=='compatible' and prod['rollups']['browser']=='151.0.7922.34','locked producer');must(prod['rollups']['sourceManifestSha256']==d['manifestSha256'],'rollup pin');
 if i<4:must(sha(pack(prior[raw['edition']]))==d['recordDigest'],'entire Q210 archived row digest')
 if i:must(raw['history']['commonFramesAndRollups']==502+(i-1)*30 and raw['history']['preservedDaily']==202+(i-1)*30,'exact overlap/daily retention')
 for key in ('recordDigest','manifestSha256'):must(len(d[key])==64,'digest')
stages=a['stages'];must(len(stages)==8,'two controls + six subsequent');mapping={};shell={}
for x in stages:
 mode=x['mode'];n=x['generation'];d=x['descriptor'];p=x['pointer'];must(sha(pack(d))==p['active'],'descriptor SHA');must(d['identity']==identity and d['manifestSha256']==r[n-1]['record']['manifestSha256'],'descriptor identity');must(d['researchSourceSha256']['Q-223/patch.py']==sha((H/'patch.py').read_bytes()) and d['researchSourceSha256']['Q-223/resource-cache.mjs']==sha((H/'resource-cache.mjs').read_bytes()),'actual source pins');must(len(d['sharedAssets']['files'])==87 and sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],'exact immutable map inventory');
 must(p['active']==p['retained'][0] and p['previous']==p['retained'][1] and len(p['retained'])==min(3,n),'edition retention')
 non={k:v for k,v in d['files'].items() if not k.startswith('data/snapshots/')};must(mode not in shell or shell[mode]==non,'same shell across swaps');shell[mode]=non
 for name in d['files']:must(not any(x in name.split('/') for x in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','checkpoints')),'no client solver')
 if mode=='candidate':
  for rawid,id in x['mapping']['ids'].items():must(rawid not in mapping or mapping[rawid]==id,'immutable same ID');mapping[rawid]=id
must(len(mapping)==8,'eight candidate editions');must(mapping[r[0]['raw']['edition']] not in next(x for x in stages if x['generation']==8)['pointer']['retained'],'first old shell evicted')
# Independently sum only explicit reachable payload and nominal raster bytes.
def known(v):
 g=v['globe'];a=v['atlas'];c=v['context'];return sum(g[k] for k in ('baseBytes','overlayBytes','heightGridBytes','heightTextureBytes','geometryBytes','imageDataBytes','canvasBytes'))+g['coarse']['bytes']+g['fine']['bytes']+a['bytes']+a['canvasBytes']+c['baseBytes']+c['artBytes']+c['tiles']['bytes']+c['canvasBytes']+sum(v[k]['bytes'] for k in ('globeCompressed','atlasCompressed','contextCompressed'))+v['assetCatalog']['rawBytes']
must(b['denied']==0 and len(b['results'])==7,'real browser runs');must(b['checks']>=700,'browser assertion inventory');
for v in b['results']:
 must(v['requests']>0 and len(v['resources'])>=25,'resource observations');must(v['knownPeakBytes']==max(known(x) for x in v['resources']),'independent referenced byte peak')
 for x in v['resources']:
  must(known(x)==x['knownBytes'],'independent counted byte sum')
  if v['mode']=='candidate':
   for k in ('globeCompressed','atlasCompressed','contextCompressed'):
    q=x[k];lim=q['limit'];must(q['bytes']<=lim['bytes'] and q['peakBytes']<=lim['bytes'] and q['entries']<=lim['entries'] and q['peakActive']<=lim['concurrency'] and q['peakIncoming']<=lim['file']*lim['concurrency'] and q['queued']<=lim['queued'] and q['rejected']==0,'compressed caps + SHA clean')
   g=x['globe'];a0=x['atlas'];c=x['context'];must(g['overlayBytes']==0 and g['coarse']['cached']<=8 and g['fine']['cached']<=16 and g['decode']['peak']<=2,'decoded globe cap');must(a0['count']<=2 and a0['peak']<=2 and a0['bytes']<=11520000 and a0['active']<=1 and a0['queued']<=1,'atlas cap');must(c['tiles']['cached']<=12 and c['tiles']['inflight']<=2,'CTX cap');must(x['assetCatalog']['loads']<=1 and x['assetCatalog']['rawBytes']<=768*1024,'pinned catalog cap')
 if v['mode']=='candidate':
  must(all(v['assets'][k]['requests']==0 for k in ('globeRepeat','atlasRepeat','atlasRapid','contextRepeat','swapAssets')),'no retransmit warmed views/swaps');must(v['hashes']['postSwap']==v['hashes']['globes'][0],'pixel parity after swaps');
  by={x['name']:x for x in v['resources']};must(by['low-trim']['globe']['coarse']['cached']<=2 and by['low-trim']['globe']['fine']['cached']<=2 and by['low-trim']['globe']['heightTextureBytes']==0,'idle release');must(by['globe-park']['globe']['geometryBytes']==by['globe-park']['globe']['imageDataBytes']==0 and by['globe-park']['globe']['canvasBytes']==4,'globe park');must(by['atlas-park']['atlas']['canvasBytes']==4,'atlas park');must(by['context-closed']['context']['baseBytes']==by['context-closed']['context']['artBytes']==by['context-closed']['context']['tiles']['bytes']==0 and by['context-closed']['context']['canvasBytes']==4,'CTX close release')
 for h in v['hashes']['globes']:must(len(h['canvas']['sha256'])==64 and min(h['canvas']['size'])>1,'settled pixel SHA')
for width in (390,320,1440):
 x=next(v for v in b['results'] if v['width']==width and v['mode']=='baseline');y=next(v for v in b['results'] if v['width']==width and v['mode']=='candidate' and not v['stress']);must(x['hashes']==y['hashes'],'all exact RGBA SHA, same settled camera');must(y['knownPeakBytes']<x['knownPeakBytes'],'lower referenced resource peak');must(y['assets']['contextFirst']['requests']+y['assets']['contextRepeat']['requests']<x['assets']['contextFirst']['requests']+x['assets']['contextRepeat']['requests'],'fewer CTX network reads')
original=read(H/'original-control.json');must(original['width']==390 and original['hashes']==next(v for v in b['results'] if v['width']==390 and v['mode']=='baseline')['hashes'],'diagnostics-only control matches original uninstrumented Q217')
long=next(v for v in b['results'] if v['stress']);must(len(long['swaps'])==7 and [x['id'] for x in long['swaps']]==[mapping[r[i]['raw']['edition']] for i in range(1,8)],'seven real data-only edition transitions');must(all(x['model']==long['swaps'][0]['model'] and x['utc']==long['swaps'][0]['utc'] for x in long['swaps']),'exact archive cursor preserved');must(any(x['name']=='twelve-noops' for x in long['resources']),'twelve no-op refreshes');must(long['assets']['swapAssets']['requests']==0,'zero map transfer throughout persistent hot swaps and revisits')
race=b['raceProof'];must(race['resources']['atlasCompressed']['rejected']==1 and race['net']['maxPerURL']==2 and race['net']['requests']<=10,'same-length corruption fails SHA; exactly one retry');must(race['atlas']==next(v for v in b['results'] if v['width']==390 and v['mode']=='candidate' and not v['stress'])['hashes']['atlases'][5],'rapid latest exact')
for n in ('patch.py','assemble.py','verify.py'):
 ast.parse((H/n).read_text());must(True,'syntax')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from patch import q210;from assemble import record_digest
 w=P(sys.argv[1]);
 for x in stages:
  n=x['generation'];store=w/(x['mode'] if n==2 else 'gen'+str(n));p,ds,_=q210.validate_store(store);must(p==x['pointer'] and ds[0]==x['descriptor'],'actual stage inventory');must(record_digest(store,p['active'])==r[n-1]['record'],'actual all rows/rollups');must(record_digest(store,p['previous'])==r[n-2]['record'],'actual all predecessor rows/rollups');must(q210.overlap(store,p['previous'],p['active'])==r[n-1]['raw']['history'],'actual independent exact overlap');
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':b['checks'],'unitChecks':u['checks'],'actualFullStage':len(sys.argv)>1,'IXUnchanged':True},ensure_ascii=False))
