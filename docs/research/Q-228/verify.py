#!/usr/bin/env python3
"""Independent compact evidence checks, optional actual complete preview inventory."""
from pathlib import Path as P
import gzip,hashlib,json,sys,ast,math
H=P(__file__).resolve().parent;checks=0
def must(x,label):
 global checks;checks+=1
 if not x:raise AssertionError(label)
def sha(b):return hashlib.sha256(b).hexdigest()
def pack(x):return (json.dumps(x,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
def read(p):return json.loads(p.read_bytes())
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
def stat(a):
 b=sorted(a);return dict(count=len(b),max=b[-1]if b else None,p50=b[len(b)//2]if b else None,p95=b[max(0,math.ceil(len(b)*.95)-1)]if b else None)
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
 mode=x['mode'];n=x['generation'];d=x['descriptor'];p=x['pointer'];must(sha(pack(d))==p['active'],'descriptor SHA');must(d['sourceCommit']=='56c34e324d7e97368d37b86c527acb4a57a7387c','exact source commit');must(d['identity']==identity and d['manifestSha256']==r[n-1]['record']['manifestSha256'],'descriptor identity');must(all(d['researchSourceSha256'][g+'/'+n]==sha((H.parent/g/n).read_bytes()) for g,ns in {'Q-223':['patch.py','resource-cache.mjs'],'Q-222':['integrate.py'],'Q-216':['patch.py','geometry.py'],'Q-217':['patch.py'],'Q-211':['state-patch.py','q211-state.js'],'Q-228':['integrate.py']}.items() for n in ns),'actual source pins');must(len(d['sharedAssets']['files'])==87 and sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],'exact immutable map inventory');
 must(p['active']==p['retained'][0] and p['previous']==p['retained'][1] and len(p['retained'])==min(3,n),'edition retention')
 non={k:v for k,v in d['files'].items() if not k.startswith('data/snapshots/')};must(mode not in shell or shell[mode]==non,'same shell across swaps');shell[mode]=non
 for name in d['files']:must(not any(x in name.split('/') for x in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','checkpoints')),'no client solver')
 if mode=='candidate':
  for rawid,id in x['mapping']['ids'].items():must(rawid not in mapping or mapping[rawid]==id,'immutable same ID');mapping[rawid]=id
must(len(mapping)==8,'eight candidate editions');must(mapping[r[0]['raw']['edition']] not in next(x for x in stages if x['generation']==8)['pointer']['retained'],'first old shell evicted')
c0=next(x['descriptor'] for x in stages if x['mode']=='baseline')
c1=next(x['descriptor'] for x in stages if x['mode']=='candidate' and x['generation']==2)
must(c0['files'].keys()==c1['files'].keys(),'same module inventory')
must({k for k in c0['files'] if c0['files'][k]!=c1['files'][k]}=={'src/context-viewer.js','src/detail-lod.js','src/detail-worker.js','src/globe.js','src/regional-atlas.js'},'only Q223 presentation changes')
must(all(c0[k]==c1[k] for k in ('coverage','identity','manifestSha256','sharedAssets','sharedChunks')),'same raw physical and map packages')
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
prior223=gz(H.parent/'Q-223/browser-verification.json.gz')
priorAssembly=gz(H.parent/'Q-223/assembly.json.gz')
must([x['record'] for x in r]==[x['record'] for x in priorAssembly['reports']],'all eight Q223 actual record digests')
for w in (390,320,1440):
 old=next(v for v in prior223['results'] if v['width']==w and v['mode']=='baseline')
 cur=next(v for v in b['results'] if v['width']==w and v['mode']=='candidate' and not v['stress'])
 must(old['hashes']==cur['hashes'],'integrated final pixels equal earlier unmodified Q217 '+str(w))
long=next(v for v in b['results'] if v['stress']);must(len(long['swaps'])==7 and [x['id'] for x in long['swaps']]==[mapping[r[i]['raw']['edition']] for i in range(1,8)],'seven real data-only edition transitions');must(all(x['model']==long['swaps'][0]['model'] and x['utc']==long['swaps'][0]['utc'] for x in long['swaps']),'exact archive cursor preserved');must(any(x['name']=='twelve-noops' for x in long['resources']),'twelve no-op refreshes');must(long['assets']['swapAssets']['requests']==0,'zero map transfer throughout persistent hot swaps and revisits')
race=b['raceProof'];must(race['resources']['atlasCompressed']['rejected']==1 and race['net']['maxPerURL']==2 and race['net']['requests']<=10,'same-length corruption fails SHA; exactly one retry');must(race['atlas']==next(v for v in b['results'] if v['width']==390 and v['mode']=='candidate' and not v['stress'])['hashes']['atlases'][5],'rapid latest exact')
reports=r
browser=gz(H/'motion-verification.json.gz');must(browser['complete']and browser['denied']==0,'no forbidden requests');runs=browser['results'];must(len(runs)==6 and browser['checks']>100,'six real browser runs')
for w in (390,320,1440):
 a=next(q for q in runs if q['width']==w and q['mode']=='baseline');b=next(q for q in runs if q['width']==w and q['mode']=='adaptive')
 must([o['settled']for o in a['motion']['observed']]==[o['settled']for o in b['motion']['observed']],'exact settled three zooms');must(a['motion']['overlays']==b['motion']['overlays'],'exact four overlays');must(all(x['meta']['impactVisible']=='true'for x in a['motion']['overlays']),'actual focused impact');must(a['motion']['overlays'][2]['meta']['thermalKernel']=='surface-v1','actual thermal map')
 for r in (a,b):
  must(r['maxFrames']==1 and r['unchangedCanvas'],'actual same Canvas and single frame');must(r['beforePixels']==r['afterPixels'],'exact same image across edition');must(abs(r['scrollDelta'])<=2,'scroll retained');must(r['samples']>0 and r['peak']['rssKb']>0,'host metrics');must(r['peakBacking']>=r['mem0']['heap']['backingStorageSize'],'actual peak backing');must(r['switchNetwork']['requests']>0 and r['switchNetwork']['bytes']>0,'real new records downloaded');must(r['checks']>=20,'per run assertions')
  for j,o in enumerate(r['motion']['observed']):
   must(o['presses']==[0,5,17][j]and o['settled']['zoom']==['100%','184%','799%'][j],'zoom tier');must(not o['settled']['previewVisible'],'settled badge hidden');dims=[o['settled']['width'],o['settled']['height']]
   for k in ('spin','drag'):
    t=o[k];rs=t['rows'];must(len(rs)>0 and t['gaps']['count']>5 and t['elapsed']>=2500,'actual motion capture');must(t['settledDims']==dims,'full settled dimensions restored');
    if r['mode']=='adaptive':
     z=t['resources'];g=z['globe'];must(g['decode']['peak']<=2 and g['coarse']['cached']<=8 and g['fine']['cached']<=16,'motion resource caps');
     for h in ('globeCompressed','atlasCompressed','contextCompressed'):
      pool=z[h];lim=pool['limit'];must(pool['bytes']<=lim['bytes'] and pool['peakBytes']<=lim['bytes'] and pool['peakActive']<=lim['concurrency'] and pool['entries']<=lim['entries'] and pool['rejected']==0,'motion compressed caps and valid SHA')
    must(t['gaps']==stat(t['gapRows']),'raw RAF gap timing');must(t['draws']==stat([x['ms']for x in rs]),'raw frame timings');must(t['edge']==stat([max(x['width'],x['height'])for x in rs]),'raw edge timings')
    for key in ('geometry','raster','ui','blit'):must(t[key]==stat([x[key]for x in rs]),'raw phase timing')
    must(t['badgeRows']==sum(x['preview']for x in rs),'badge count');must(t['reducedRows']==sum(x['previewLimit']>0 and x['previewLimit']<x['previewOriginal']and x['quality']=='interactive'for x in rs),'reduced count');must(t['previewRows']==sum(x['quality']=='interactive'for x in rs),'preview count')
    for x in rs:
     if x['preview']:must(x['quality']=='interactive'and j>0,'badge only for reduced preview')
     if x['quality']=='interactive'and j>0:must(min(x['previewOriginal'],280)<=max(x['width'],x['height'])<=x['previewOriginal'],'preview edge bounded')
 must(set(['active drag','drag race','wheel inverse race'])<=set(b['guards']),'gesture guards all widths');must(a['guards']==[],'baseline comparable')
prior222=gz(H.parent/'Q-222/browser-verification.json.gz')
for w in (390,320,1440):
 old=next(x for x in prior222['results'] if x['width']==w and x['mode']=='adaptive')
 new=next(x for x in runs if x['width']==w and x['mode']=='adaptive')
 must([x['settled'] for x in old['motion']['observed']]==[x['settled'] for x in new['motion']['observed']],'Q222 archived exact motion settled pixels')
 must(old['motion']['overlays']==new['motion']['overlays'],'Q222 archived exact overlay pixels')
last=next(x for x in runs if x['width']==1440 and x['mode']=='adaptive');must(set(['offline','bad-pointer','bad-descriptor','chunk','rollup','shell','paint','omitted A/B','interaction race','rollback pointer','retired shell path','retired existing worker and shared assets'])<=set(last['guards']),'extended guards');
sg=read(H/'settle-guard.json');must(sg['status']=='PASS'and sg['denied']==0 and sg['checks']>=50,'settle and cold worker real browsers');must({x['width']for x in sg['runs']}=={390,320,1440},'settle widths');
for x in sg['runs']:must(x['settlingRejected']and x['sameCanvas']and x['retiredColdWorker'],'settle/retention guards')

for n in ('integrate.py','assemble.py','verify.py'):
 ast.parse((H/n).read_text());must(True,'syntax')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from integrate import q210;from assemble import record_digest
 w=P(sys.argv[1]);
 for x in stages:
  n=x['generation'];store=w/(x['mode'] if n==2 else 'gen'+str(n));p,ds,_=q210.validate_store(store);must(p==x['pointer'] and ds[0]==x['descriptor'],'actual stage inventory');must(record_digest(store,p['active'])==reports[n-1]['record'],'actual all rows/rollups');must(record_digest(store,p['previous'])==reports[n-2]['record'],'actual all predecessor rows/rollups');must(q210.overlap(store,p['previous'],p['active'])==reports[n-1]['raw']['history'],'actual independent exact overlap');
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':sum(x['checks'] for x in (gz(H/'browser-verification.json.gz'),gz(H/'motion-verification.json.gz'),sg)),'unitChecks':u['checks'],'actualFullStage':len(sys.argv)>1,'IXUnchanged':True},ensure_ascii=False))
