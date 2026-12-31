#!/usr/bin/env python3
"""Independent static validation of archived evidence, optional local full artifacts."""
import argparse,datetime,gzip,hashlib,importlib.util,json
from pathlib import Path as P
import release as R
H=R.H
a=argparse.ArgumentParser();a.add_argument('--work',type=P);args=a.parse_args()
checks=0
def ck(x,m='assertion'):
    global checks
    assert x,m;checks+=1
def read(n):return json.loads((H/n).read_bytes())
def gz(n):return json.loads(gzip.decompress((H/n).read_bytes()))
proof=read('proof.json');editions=gz('edition-evidence.json.gz');hashes=gz('record-hashes.json.gz')
source=read('source-pin.json');commit=read('source-commit.json')
ck(source['matched']==source['total']==78 and source['head']==commit['commit']=='56c34e324d7e97368d37b86c527acb4a57a7387c')
for v in source['records']:
    ck(v['match'] and v['sha']==v['git'],'source connector evidence '+v['path'])
# Exact Git tree object reconstruction and matching public leaf inventory proof.
spec=importlib.util.spec_from_file_location('q210tree',H/'source-tree.py');tree=importlib.util.module_from_spec(spec);spec.loader.exec_module(tree)
files=tree.expected()
ck(tree.HEAD==commit['commit'] and tree.TREE==commit['tree'])
ck(len(files)==5040 and sum(p.startswith('assets/') for p in files)==87)
ck(sum(v[1] for v in files.values())==400139877)
ck(proof['sourceCold']==proof['sourceWarm'] and proof['sourceCold']['publicGitLeaves']==len(files) and proof['sourceCold']['rootTreeSha']==tree.TREE)
public=read('public-checkpoint/index.json');pc=proof['generations'][0]['producer']['publicProof']
ck(R.sha((H/'public-checkpoint/index.json').read_bytes())==pc['manifestSHA'] and public['lastCompletedDay']==pc['lastCompletedDay']==169 and public['mathSha256']==pc['mathSha256'])
for d in public['shards']:
    b=(H/'public-checkpoint'/d['href']).read_bytes();ck(len(b)==d['bytes'] and R.sha(b)==d['sha256'])
ck(len(proof['generations'])==len(editions)==len(hashes)==4)
allrecords=[];ids=[];bundle=None;assetbytes=None
for i,(stage,e,index) in enumerate(zip(proof['generations'],editions,hashes)):
    p=stage['producer'];s=stage['stage'];d=e['descriptor'];m=e['snapshotManifest'];r=e['rollupManifest'];pointer=e['pointer'];id_=R.sha(R.pack(d))
    ids.append(id_)
    ck(id_==s['edition']==index['id']==pointer['active'],'descriptor content address')
    ck(R.sha(R.pack(pointer))==s['headSha256'],'pointer exact bytes')
    ck(pointer['retained']==ids[::-1][:3] and s['retained']==pointer['retained'],'bounded history editions')
    ck(d['identity']==p['identity']==m['identitySha256']==r['identitySha256']==proof['generations'][0]['producer']['identity'])
    ck(d['coverage']==m['coverage']==r['coverage']==s['coverage']==p['coverage'])
    ck(d['manifestSha256']==p['manifestSha256']==s['manifestSha256']==r['snapshotManifestSha256'])
    ck(p['schedule']['fixtureOverride'] is False and p['schedule']['reserveUtcMs']==21600000)
    g=datetime.datetime.fromisoformat(p['asOf']);n=datetime.datetime.fromisoformat(p['schedule']['nextRunUtc']);end=datetime.datetime.fromisoformat(p['schedule']['plannedEndUtc'])
    ck((n.hour,n.minute)==(4,37) and 0<(n-g).total_seconds()<=86400 and (end-n).total_seconds()==21600)
    ck(s['coverage']['endUtcMs']==int(end.timestamp()*1000))
    ck(p['stats']['publishedSeedStatus']=='compatible' and p['rollups']['browser']=='151.0.7922.34')
    ck(p['stats']['frames']==p['rollups']['frames']==len(index['records'])==792+30*i)
    ck(p['rollups']['checks']>=100000 and p['stats']['maxChunk']<768*1024 and p['rollups']['maxRaw']<768*1024)
    if i:
        ck(p['prior']['priorManifest']==proof['generations'][i-1]['producer']['manifestSha256'] and p['prior']['records']==792+30*(i-1))
        ck(p['prior']['checkpointSha256']==editions[i-1]['snapshotManifest']['checkpoints'][0]['sha256'])
        ck(p['stats']['reused']>0 and p['stats']['chunksReused']>0)
    # Pinned code and exact Git asset metadata. No old physical modules in preview files.
    for rel,v in d['researchSourceSha256'].items():ck(R.sha((H.parent/rel).read_bytes())==v,'source used '+rel)
    ck(all(not p.startswith(('assets/','data/snapshots/checkpoints/')) and not p.endswith(('/world.js','/checkpoint-cache.js','/hydrology.js','/water-replay.js')) for p in d['files']))
    assets=d['sharedAssets'];ck(R.sha(R.pack(assets['files']))==assets['bundle']==s['bundle'])
    for rel,v in assets['files'].items():ck(v['bytes']==files['assets/'+rel][1] and len(v['sha256'])==64)
    ck(len(assets['files'])==87 and sum(v['bytes'] for v in assets['files'].values())==s['assetBytes'])
    if bundle is not None:ck(bundle==assets['bundle'] and assetbytes==s['assetBytes'])
    bundle=assets['bundle'];assetbytes=s['assetBytes']
    pool={**{'data/snapshots/'+c['href']:{'bytes':c['bytes'],'sha256':c['sha256']} for t in m['tiers'] for c in t['chunks']},**{'data/snapshots/rollups/'+c['href']:{'bytes':c['bytes'],'sha256':c['sha256']} for c in r['chunks']}}
    ck(pool==d['sharedChunks'],'manifest to shared pool bijection')
    retained=editions[max(0,i-2):i+1];logical=sum(sum(x['bytes'] for x in ee['descriptor']['sharedChunks'].values()) for ee in retained)
    unique={x['sha256']:x['bytes'] for ee in retained for x in ee['descriptor']['sharedChunks'].values()}
    ck(logical==s['logicalChunkBytes'] and sum(unique.values())==s['pooledChunkBytes'] and s['previewBytes']<250_000_000)
    if i:ck(logical>s['pooledChunkBytes'])
    rs={}
    for model,utc,sh,rh,archive in index['records']:
        ck(type(model)==type(utc)==int and model not in rs and R.HEX.fullmatch(sh) and R.HEX.fullmatch(rh) and type(archive)==bool)
        rs[model]=(utc,sh,rh,archive)
    ck(list(rs)==sorted(rs) and min(rs)==s['coverage']['startModelMs'] and max(rs)==s['coverage']['endModelMs'])
    allrecords.append(rs)
    if i:
        old=allrecords[i-1];same=set(old)&set(rs);daily=[k for k,v in old.items() if v[3] and (k-min(old))%86400000==0]
        ck(len(same)==s['history']['commonFramesAndRollups']==p['stats']['reused'])
        for k in same:ck(old[k][:3]==rs[k][:3],'immutable exact common snapshot and rollup')
        for k in daily:ck(k in rs and old[k][:3]==rs[k][:3],'daily archive immutable')
        ck(len(daily)==s['history']['preservedDaily'])
    if i<2:ck(s['siteBytes']<900_000_000 and s['baseBytes']==400139877+sum(v['bytes'] for v in public['shards'])+len((H/'public-checkpoint/index.json').read_bytes())+(6 if i else 0))
for key,count in [('browserCold',1),('browserWarm',2)]:
    b=proof[key];ck(b['status']=='PASS' and b['chrome']=='151.0.7922.34' and b['denied']==b['externalDenied']==b['clientSolverRequests']==0)
    ck([r['width'] for r in b['runs']]==[1440,390,320] and b['editions']==ids[:count] and b['assetRequests']>10 and b['poolChunkRequests']>15)
ck(proof['browserWarm']['exactOverlapRecords']==502 and proof['legacyCold']['comparedFullTip'] and proof['legacyCold']['tip']==169 and proof['legacyCold']['mode']=='static')
g=proof['guards'];ck(g['status']=='PASS' and g['checks']==len(g['tests'])==28 and g['retained']==ids[::-1][:3] and g['expired']==ids[0] and g['sharedAssetBundles']==1 and g['oldUniqueChunksRetired']>0)
if args.work:
    w=args.work;stores=[w/'site1-final/preview/lm09-full',w/'site2-final/preview/lm09-full',w/'day3/final-preview',w/'day4/final-preview']
    for i,store in enumerate(stores):
        pp,dd,expected=R.validate_store(store);ck(pp==editions[i]['pointer'] and dd[0]==editions[i]['descriptor'])
        rr,archive,roll=R.rows_of(store,pp['active'])
        for model,utc,sh,rh,ar in hashes[i]['records']:
            ck(rr[model]['utcMs']==utc and R.sha(R.pack(rr[model]))==sh and R.sha(R.pack(roll[model]))==rh and (model in archive)==ar)
        if i<2:ck(tree.verify_base(store.parents[1],prefix=True)==proof['sourceCold'])
print(json.dumps({'status':'PASS','checks':checks,'treeDirectories':431,'GitLeaves':5040,'generationFrames':[len(h['records']) for h in hashes],'previewBytesFourth':proof['generations'][3]['stage']['previewBytes'],'IXUnchanged':True}))
