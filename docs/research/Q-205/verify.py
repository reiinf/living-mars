#!/usr/bin/env python3
"""Independent static verification of Q205 evidence, optional staged full artifact."""
import argparse,gzip,hashlib,io,json,re,pathlib
P=pathlib.Path;H=P(__file__).resolve().parent;ROOT=H.parents[2]
a=argparse.ArgumentParser();a.add_argument('--stage',type=P);x=a.parse_args();checks=0
def ck(v,m):
    global checks
    assert v,m;checks+=1
def sha(b):return hashlib.sha256(b).hexdigest()
def load(p):return json.loads(p.read_bytes())
def git(p):
    b=p.read_bytes()
    return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
source=load(H/'source-pin.json')
ck(source['head']=='4cbe03f6f7f4189c2aa73cc4ea67a4f3d9798448','canonical source pin')
for r in source['records']:ck(r['match'] and r['git']==r['local']==git(ROOT/r['path']),'pinned Git source '+r['path'])
ck(source['matched']==source['total']==len(source['records'])==68,'source scope count')
warm=load(H/'warm-stats.json');roll=load(H/'warm-rollup-verification.json');g=load(H/'guard-verification.json')
for n in ('browser-verification.json','browser-rollups-verification.json'):
    q=load(H/n);ck(q['status']=='PASS' and q['chrome']=='151.0.7922.34' and q['denied']==q['clientSolverRequests']==0,'browser proof')
    ck(q['checks']>=336 and q['exactOverlapRecords']==warm['reused']==208,'actual overlap')
    ck([r['width'] for r in q['runs']]==[1440,390,320],'widths')
ck(warm['frames']==853 and warm['sampled']==645 and warm['chunksReused']==8 and warm['publishedSeedStatus']=='compatible','warm producer')
ck(roll['frames']==warm['frames'] and roll['checks']==140404 and roll['sourceManifestSha256']==g['warm']['manifestSha256'],'rollup source bridge')
ck(g['status']=='PASS' and g['checks']==len(g['tests'])==17,'guard proof')
ck(g['warm']['previous']==g['cold']['edition'] and g['warm']['identity']==g['cold']['identity'],'retained approved identity')
def raw(p,desc):
    b=p.read_bytes();ck(len(b)==desc['bytes'] and sha(b)==desc['sha256'],'compressed digest')
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as z:r=z.read(desc['rawBytes']+1)
    ck(len(r)==desc['rawBytes'] and sha(r)==desc['rawSha256'],'raw digest')
    return json.loads(r)
def stage_edition(p,e):
    d=load(p/'release.json');ck(sha((p/'release.json').read_bytes())==e['edition'],'edition ID');ck(d['identity']==e['identity'] and d['manifestSha256']==e['manifestSha256'],'edition manifest pin')
    fs={q.relative_to(p).as_posix():q for q in p.rglob('*') if q.is_file()}
    ck(set(fs)==set(d['files'])|{'release.json'},'immutable inventory')
    for rel,desc in d['files'].items():
        b=fs[rel].read_bytes();ck(len(b)==desc['bytes'] and sha(b)==desc['sha256'] and not fs[rel].is_symlink(),'leaf '+rel)
    ck(not any(re.search(r'/(?:world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js)$|/checkpoints/',r) for r in fs),'no client solver/seeds')
    s=p/'data/snapshots';m=load(s/'manifest.json')
    ck(sha((s/'manifest.json').read_bytes())==e['manifestSha256'],'manifest bytes')
    out={}
    for t in m['tiers']:
        for c in t['chunks']:
            z=raw(s/c['href'],c);ck(z['tier']==t['id'] and z['identitySha256']==d['identity'],'snapshot identity')
            for r in z['records']:
                key=(r['modelMs'],r['utcMs'])
                if key in out:ck(out[key]==r,'duplicate endpoint exact')
                else:out[key]=r
    r=s/'rollups';im=load(r/'manifest.json')
    ck(im['snapshotManifestSha256']==e['manifestSha256'] and im['identitySha256']==d['identity'],'rollup binding')
    reports={}
    for c in im['chunks']:
        z=raw(r/c['href'],c);ck(z['identitySha256']==d['identity'],'rollup identity')
        for q in z['rows']:
            key=(q['modelMs'],q['utcMs']);ck(key in out and key not in reports,'rollup exact key')
            reports[key]=q
    ck(set(reports)==set(out),'all snapshot and rollup rows')
    return out,reports
if x.stage:
    stage=x.stage.resolve();p=load(stage/'active.json')
    ck(sha((stage/'active.json').read_bytes())==g['warm']['pointerSha256'],'atomic pointer')
    ck(p['active']==g['warm']['edition'] and p['previous']==g['cold']['edition'],'old and new pointer')
    A,Ar=stage_edition(stage/'releases'/p['previous'],g['cold'])
    B,Br=stage_edition(stage/'releases'/p['active'],g['warm'])
    ck(len(B)==853 and len(set(A)&set(B))==208,'actual new and common frames')
    for k in set(A)&set(B):ck(A[k]==B[k] and Ar[k]==Br[k],'snapshot AND rollup cross-edition equality')
    print('Stage complete:',len(A),'old frames,',len(B),'new,',len(set(A)&set(B)),'exact common')
print('PASS',checks,'independent static checks; IX unchanged')
