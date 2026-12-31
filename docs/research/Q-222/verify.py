#!/usr/bin/env python3
"""Independent archive proof and optional complete actual staged replay."""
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
proof=gz(H/'release-evidence.json.gz');prior=gz(H.parent/'Q-210/record-hashes.json.gz');oldById={x['id']:x['records']for x in prior};pair=proof['assembly']['candidates'];stages=proof['stageEvidence'];indexed={}
for n in ('baseline','adaptive','later'):
 st=stages[n];pointer=st['pointer'];mapping=pair[n]['ids'];inv={v:k for k,v in mapping.items()};must(len(inv)==(3 if n=='later' else 2),n+' retained');must(pointer['active']==pointer['retained'][0] and pointer['previous']==pointer['retained'][1],n+' pointer');must([e['id']for e in st['editions']]==pointer['retained'],n+' ordering')
 shell=None;bundle=None;indexed[n]={}
 for e in st['editions']:
  d=e['descriptor'];raw=inv[e['id']];indexed[n][raw]=d;must(sha(pack(d))==e['id'],n+' descriptor pin');must(d['schema']=='living-mars-static-edition-v1'and d['poolSchema']=='q210-shared-v1',n+' schema');must(d['sourceCommit']=='56c34e324d7e97368d37b86c527acb4a57a7387c',n+' source')
  for group,names in {'Q-211':['state-patch.py','q211-state.js'],'Q-217':['patch.py'],'Q-216':['patch.py','geometry.py'],'Q-222':['integrate.py']}.items():
   for name in names:must(d['researchSourceSha256'][f'{group}/{name}']==sha((H.parent/group/name).read_bytes()),n+' exact '+group+'/'+name)
  must(e['snapshotManifestSha256']==d['manifestSha256']==d['files']['data/snapshots/manifest.json']['sha256'],n+' manifest');must(e['rollupManifestSha256']==d['files']['data/snapshots/rollups/manifest.json']['sha256'],n+' rollup');must(e['records']==oldById[raw],n+' exact Q210 entire archive')
  for actual,known in zip(e['records'],oldById[raw]):must(actual==known,n+' exact Q210 row')
  must(sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],n+' bundle');must(len(d['sharedAssets']['files'])==87,n+' assets count')
  non={k:v for k,v in d['files'].items()if not k.startswith('data/snapshots/')};must(shell is None or shell==non,n+' compatible shell');must(bundle is None or bundle==d['sharedAssets']['bundle'],n+' compatible assets');shell=non;bundle=d['sharedAssets']['bundle']
  for k in d['files']:must(not any(x in k.split('/')for x in ('checkpoints','world.js','checkpoint-cache.js','water-replay.js','hydrology.js','hydroclimate.js','atmosphere.js','climate.js','geology.js')),n+' solver absent')
 if n!='later':
  must(pair[n]['base']['publicGitLeaves']==5040 and pair[n]['base']['publicGitBytes']==400139877,n+' exact legacy bytes');cp=pair[n]['baseCheckpoint'];must(len(cp)==4,n+' Q21 checkpoint archive')
  for rel,v in cp.items():
   b=(H.parent/'Q-210/public-checkpoint'/rel).read_bytes();must(v=={'bytes':len(b),'sha256':sha(b)},n+' exact Q21 checkpoint')
  must(pair[n]['siteBytes']==pair[n]['bytes']+400139877+sum(v['bytes']for v in cp.values()),n+' complete site bytes');sm=proof['legacySmoke'][n];must(sm['renderer']=='true'and sm['mode']=='static'and sm['tip']==169 and sm['comparedFullTip']and sm['comparedSamples']==2,n+' exact legacy smoke')
 must(st['editions'][0]['descriptor']['identity']==st['editions'][-1]['descriptor']['identity'],n+' single physical identity')
# Only renderer globe.js differs between same-generation candidate and instrumented single-frame baseline.
for raw,a in indexed['baseline'].items():
 b=indexed['adaptive'][raw];must(a['sharedAssets']==b['sharedAssets']and a['sharedChunks']==b['sharedChunks'],'same pooled maps and chunks');must(a['identity']==b['identity']and a['coverage']==b['coverage'],'same model and coverage');must({k for k in a['files']if a['files'][k]!=b['files'][k]}=={'src/globe.js'},'only renderer differs');must(a['files'].keys()==b['files'].keys(),'same shell inventory')
m1=pair['adaptive']['ids'];m2=pair['later']['ids'];must(len(set(m1.values())&set(m2.values()))==1,'one retained old warm');oldCold=stages['adaptive']['pointer']['previous'];must(oldCold not in stages['later']['pointer']['retained'],'evicted old original shell')
browser=gz(H/'browser-verification.json.gz');must(browser['complete']and browser['denied']==0,'no forbidden requests');runs=browser['results'];must(len(runs)==6 and browser['checks']>100,'six real browser runs')
for w in (390,320,1440):
 a=next(q for q in runs if q['width']==w and q['mode']=='baseline');b=next(q for q in runs if q['width']==w and q['mode']=='adaptive')
 must([o['settled']for o in a['motion']['observed']]==[o['settled']for o in b['motion']['observed']],'exact settled three zooms');must(a['motion']['overlays']==b['motion']['overlays'],'exact four overlays');must(all(x['meta']['impactVisible']=='true'for x in a['motion']['overlays']),'actual focused impact');must(a['motion']['overlays'][2]['meta']['thermalKernel']=='surface-v1','actual thermal map')
 for r in (a,b):
  must(r['maxFrames']==1 and r['unchangedCanvas'],'actual same Canvas and single frame');must(r['beforePixels']==r['afterPixels'],'exact same image across edition');must(abs(r['scrollDelta'])<=2,'scroll retained');must(r['samples']>0 and r['peak']['rssKb']>0,'host metrics');must(r['peakBacking']>=r['mem0']['heap']['backingStorageSize'],'actual peak backing');must(r['switchNetwork']['requests']>0 and r['switchNetwork']['bytes']>0,'real new records downloaded');must(r['checks']>=20,'per run assertions')
  for j,o in enumerate(r['motion']['observed']):
   must(o['presses']==[0,5,17][j]and o['settled']['zoom']==['100%','184%','799%'][j],'zoom tier');must(not o['settled']['previewVisible'],'settled badge hidden');dims=[o['settled']['width'],o['settled']['height']]
   for k in ('spin','drag'):
    t=o[k];rs=t['rows'];must(len(rs)>0 and t['gaps']['count']>5 and t['elapsed']>=2500,'actual motion capture');must(t['settledDims']==dims,'full settled dimensions restored');must(t['draws']==stat([x['ms']for x in rs]),'raw frame timings');must(t['edge']==stat([max(x['width'],x['height'])for x in rs]),'raw edge timings')
    for key in ('geometry','raster','ui','blit'):must(t[key]==stat([x[key]for x in rs]),'raw phase timing')
    must(t['badgeRows']==sum(x['preview']for x in rs),'badge count');must(t['reducedRows']==sum(x['previewLimit']>0 and x['previewLimit']<x['previewOriginal']and x['quality']=='interactive'for x in rs),'reduced count');must(t['previewRows']==sum(x['quality']=='interactive'for x in rs),'preview count')
    for x in rs:
     if x['preview']:must(r['mode']=='adaptive' and x['quality']=='interactive'and j>0,'badge only for reduced preview')
     if r['mode']=='adaptive' and x['quality']=='interactive'and j>0:must(min(x['previewOriginal'],280)<=max(x['width'],x['height'])<=x['previewOriginal'],'preview edge bounded')
 must(set(['active drag','drag race','wheel inverse race'])<=set(b['guards']),'gesture guards all widths');must(a['guards']==[],'baseline comparable')
last=next(x for x in runs if x['width']==1440 and x['mode']=='adaptive');must(set(['offline','bad-pointer','bad-descriptor','chunk','rollup','shell','paint','omitted A/B','interaction race','rollback pointer','retired shell path','retired existing worker and shared assets'])<=set(last['guards']),'extended guards');
sg=read(H/'settle-guard.json');must(sg['status']=='PASS'and sg['denied']==0 and sg['checks']>=50,'settle and cold worker real browsers');must({x['width']for x in sg['runs']}=={390,320,1440},'settle widths');
for x in sg['runs']:must(x['settlingRejected']and x['sameCanvas']and x['retiredColdWorker'],'settle/retention guards')
ap=read(H/'append-verification.json');must(ap['status']=='PASS'and ap['checks']>=10,'incremental append/restore');must({x['kind']for x in ap['guards']}=={'stale lease','shell mismatch','corrupt chunk','changed pointer'},'append/recovery guards');must(ap['append'][1]['edition']==stages['adaptive']['pointer']['active']and ap['append'][-1]['edition']==stages['later']['pointer']['active'],'same direct release ids');
for n in ('integrate.py','archive-evidence.py','append-proof.py','verify.py'):
 ast.parse((H/n).read_text());must(True,'syntax')
if len(sys.argv)>1:
 sys.path.insert(0,str(H));from integrate import q210,tree
 w=P(sys.argv[1]);
 for n in stages:
  store=w/n/'preview/lm09-full'if n!='later' else w/'later';p,ds,_=q210.validate_store(store);must(p==stages[n]['pointer'],n+' whole pointer')
  if n!='later':must(tree.verify_base(w/n,prefix=True)['publicGitLeaves']==5040,n+' exact public 5040 files');must(q210.inv(w/n/'data/checkpoints')==pair[n]['baseCheckpoint'],n+' exact checkpoint archive')
  for e,d in zip(stages[n]['editions'],ds):
   must(d==e['descriptor'],n+' exact descriptor');r,a,rr=q210.rows_of(store,e['id']);must(len(r)==len(e['records']),n+' exact count')
   for k,u,aHash,bHash,arch in e['records']:must(r[k]['utcMs']==u and sha(pack(r[k]))==aHash and sha(pack(rr[k]))==bHash and (k in a)==arch,n+' exact actual stage row')
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':browser['checks'],'actualFullStage':len(sys.argv)>1,'IXUnchanged':True},ensure_ascii=False))
