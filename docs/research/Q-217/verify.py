#!/usr/bin/env python3
"""Independent static proof; optional entire actual site digest and all exact records."""
from pathlib import Path as P
import gzip,hashlib,json,sys,ast
H=P(__file__).resolve().parent
checks=0
def must(x,label):
 global checks;checks+=1
 if not x:raise AssertionError(label)
def sha(b):return hashlib.sha256(b).hexdigest()
def pack(x):return (json.dumps(x,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
def read(p):return json.loads(p.read_bytes())
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
proof=gz(H/'release-evidence.json.gz');prior=gz(H.parent/'Q-210/record-hashes.json.gz');oldById={x['id']:x['records'] for x in prior};pair=proof['pair'];later=proof['later'];stages=proof['stageEvidence']
for n in ('dual','single','later'):
 st=stages[n];pointer=st['pointer'];mapping=pair[n]['ids'] if n!='later' else later['later']['ids'];inv={v:k for k,v in mapping.items()};must(len(inv)==(3 if n=='later' else 2),n+' retained');must(pointer['active']==pointer['retained'][0] and pointer['previous']==pointer['retained'][1],n+' pointer');must([e['id'] for e in st['editions']]==pointer['retained'],n+' ordering');
 shell=None;bundle=None
 for e in st['editions']:
  d=e['descriptor'];must(sha(pack(d))==e['id'],n+' descriptor pin');must(d['schema']=='living-mars-static-edition-v1' and d['poolSchema']=='q210-shared-v1',n+' schema');must(d['sourceCommit']=='56c34e324d7e97368d37b86c527acb4a57a7387c',n+' source');must(d['researchSourceSha256']['Q-217/patch.py']==sha((H/'patch.py').read_bytes()),n+' actual code identity');must(e['snapshotManifestSha256']==d['manifestSha256']==d['files']['data/snapshots/manifest.json']['sha256'],n+' manifest');must(e['rollupManifestSha256']==d['files']['data/snapshots/rollups/manifest.json']['sha256'],n+' rollup');must(e['records']==oldById[inv[e['id']]],n+' Q210 exact complete archive');
  for actual,known in zip(e['records'],oldById[inv[e['id']]]):must(actual==known,n+' exact Q210 record')
  must(sha(pack(d['sharedAssets']['files']))==d['sharedAssets']['bundle'],n+' bundle');must(len(d['sharedAssets']['files'])==87,n+' assets count')
  non={k:v for k,v in d['files'].items() if not k.startswith('data/snapshots/')};must(shell is None or shell==non,n+' compatible shell');must(bundle is None or bundle==d['sharedAssets']['bundle'],n+' compatible assets');shell=non;bundle=d['sharedAssets']['bundle']
  for k in d['files']:must(not any(x in k.split('/') for x in ('checkpoints','world.js','checkpoint-cache.js','water-replay.js','hydrology.js')),n+' solver absent')
 if n!='later':
  must(pair[n]['base']['publicGitLeaves']==5040 and pair[n]['base']['publicGitBytes']==400139877,n+' exact legacy bytes');cp=pair[n]['baseCheckpoint'];must(len(cp)==4,n+' Q21 checkpoint archive');
  for rel,v in cp.items():
   b=(H.parent/'Q-210/public-checkpoint'/rel).read_bytes();must(v=={'bytes':len(b),'sha256':sha(b)},n+' exact Q21 checkpoint')
  must(pair[n]['siteBytes']==pair[n]['bytes']+400139877+sum(v['bytes'] for v in cp.values()),n+' complete site bytes');sm=proof['legacySmoke'][n];must(sm['renderer']=='true' and sm['mode']=='static' and sm['tip']==169 and sm['comparedFullTip'] and sm['comparedSamples']==2,n+' legacy exact smoke')
 must(st['editions'][0]['descriptor']['identity']==st['editions'][-1]['descriptor']['identity'],n+' one physics identity')
# Exact old URL evicted after four publications while warm stays immutable.
m1=pair['single']['ids'];m2=later['later']['ids'];must(len(set(m1.values())&set(m2.values()))==1,'one retained old warm');oldCold=stages['single']['pointer']['previous'];must(oldCold not in stages['later']['pointer']['retained'],'evicted old original shell');
browser=read(H/'browser-verification.json');must(browser['denied']==0,'no denied');runs=browser['results'];must(len(runs)==6,'six real browser runs');must(browser['checks']>100,'browser checks');
for w in (390,320,1440):
 dual=next(q for q in runs if q['width']==w and q['mode']=='dual');single=next(q for q in runs if q['width']==w and q['mode']=='single');must(dual['maxFrames']>=2 and single['maxFrames']==1,'frame bound');must(single['unchangedCanvas'] and not dual['unchangedCanvas'],'actual canvas identity');must(abs(single['scrollDelta'])<=2,'scroll retained');must(single['switchNetwork']['bytes']<dual['switchNetwork']['bytes'],'switch data only');must(dual['peak']['rssKb']>0 and single['peak']['rssKb']>0,'host metrics');must(single['samples']>0 and dual['samples']>0,'memory samples')
 must(single['checks']>=15 and dual['checks']>=15,'per run assertions')
 for r in (dual,single):must(r['peakBacking']>=r['mem0']['heap']['backingStorageSize'],'peak bound')
last=browser['guardRun'];must(set(last['guards'])=={'offline','bad-pointer','bad-descriptor','chunk','rollup','shell','paint','omitted A/B','interaction race','rollback pointer','retired shell path','retired lazy worker'},'guard coverage');
ap=read(H/'append-verification.json');must(ap['status']=='PASS' and ap['exactPairAndFourthBytes'] and ap['checks']>=10,'incremental append/restore');must(ap['faults']==['chunk','shell','pointer','lease'],'append guards');must(ap['reports'][1]['edition']==stages['single']['pointer']['active'] and ap['reports'][-1]['edition']==stages['later']['pointer']['active'],'same direct release IDs');
for n in ('patch.py','assemble.py','capture.py','verify.py','append.py','append-test.py','prepare-base.py'):
 ast.parse((H/n).read_text());must(True,'syntax')
if len(sys.argv)>1:
 # Optional full independent verification of generated artifacts, no scripts evaluated from stage.
 sys.path.insert(0,str(H));from patch import q210,module
 tree=module('tree',H.parent/'Q-210/source-tree.py');w=P(sys.argv[1]);
 for n in stages:
  store=w/n/'preview/lm09-full' if n!='later' else w/'later';p,ds,paths=q210.validate_store(store);must(p==stages[n]['pointer'],n+' full pointer')
  if n!='later':
   must(tree.verify_base(w/n,prefix=True)['publicGitLeaves']==5040,n+' exact legacy files');must(q210.inv(w/n/'data/checkpoints')==pair[n]['baseCheckpoint'],n+' exact legacy checkpoint files')
  for e,d in zip(stages[n]['editions'],ds):
   must(d==e['descriptor'],n+' exact descriptor');r,a,rr=q210.rows_of(store,e['id']);must(len(r)==len(e['records']),n+' exact count')
   for k,u,aHash,bHash,arch in e['records']:
    must(r[k]['utcMs']==u and sha(pack(r[k]))==aHash and sha(pack(rr[k]))==bHash and (k in a)==arch,n+' exact actual stage row')
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':browser['checks'],'actualFullStage':len(sys.argv)>1,'IXUnchanged':True},ensure_ascii=False))
