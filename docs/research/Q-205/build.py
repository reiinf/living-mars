#!/usr/bin/env python3
"""Isolated static release assembly; never deploys, never modifies repository."""
import argparse, fcntl, gzip, hashlib, io, json, os, pathlib, re, shutil, subprocess, tempfile
P=pathlib.Path
HERE=P(__file__).resolve().parent
ROOT=HERE.parents[2]
def req(v,m):
    if not v: raise ValueError(m)
def sha(b): return hashlib.sha256(b).hexdigest()
def pack(x): return (json.dumps(x,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n').encode()
def read(p): return json.loads(p.read_bytes())
def gitblob(p):
    b=p.read_bytes()
    return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()
def files(root):
    out={}
    for p in sorted(root.rglob('*')):
        req(not p.is_symlink(),'symlink in immutable edition')
        if p.is_file():
            req(p.stat().st_nlink==1,'linked file in immutable edition')
            relish=p.relative_to(root).as_posix()
            req(not any(x.startswith('.') for x in relish.split('/')),'hidden file')
            b=p.read_bytes()
            out[relish]={'bytes':len(b),'sha256':sha(b)}
    return out
def replace(p,old,new):
    s=p.read_text()
    req(s.count(old)==1,'app patch anchor '+old[:100]);p.write_text(s.replace(old,new))
def verify_pack(stage):
    d=stage/'data/snapshots'; req((d/'manifest.json').stat().st_size<=768*1024,'manifest size');m=read(d/'manifest.json')
    req(m['schema']=='living-mars-snapshots-v1','manifest schema')
    req(sha(json.dumps(m['identity'],ensure_ascii=False,separators=(',',':')).encode())==m['identitySha256'],'identity pin')
    req(sha((stage/'data/world.json').read_bytes())==m['identity']['worldSha256'],'world pin')
    req(sha((stage/'data/observation-clock.json').read_bytes())==m['identity']['clockSha256'],'clock pin')
    seen=set()
    for tier in m['tiers']:
        for c in tier['chunks']:
            href=c['href'];req(href=='chunks/'+c['sha256']+'.json.gz','chunk path')
            req(href not in seen,'duplicate chunk');seen.add(href)
            req((d/href).stat().st_size<=768*1024,'chunk size');b=(d/href).read_bytes();req(len(b)==c['bytes'] and sha(b)==c['sha256'],'chunk digest')
            req(c['rawBytes']<=2*1024*1024,'raw cap')
            with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz: raw=gz.read(c['rawBytes']+1)
            req(len(raw)==c['rawBytes'] and sha(raw)==c['rawSha256'],'raw digest')
            x=json.loads(raw);req(x['identitySha256']==m['identitySha256'] and x['tier']==tier['id'] and len(x['records'])==c['count'],'chunk identity')
    req(seen=={p.relative_to(d).as_posix() for p in (d/'chunks').glob('*')},'unexpected chunk')
    rollup=d/'rollups/manifest.json'
    if rollup.exists():
        req(rollup.stat().st_size<=768*1024,'rollup manifest size');r=read(rollup)
        req(r['schema']=='living-mars-rollups-v1' and r['snapshotManifestSha256']==sha((d/'manifest.json').read_bytes()) and r['identitySha256']==m['identitySha256'] and r['coverage']==m['coverage'] and r['producerRuntime']==m['producerRuntime'],'optional sidecar must bind exact snapshot manifest')
        seen=set();count=0
        for c in r['chunks']:
            href=c['href'];req(href=='chunks/'+c['sha256']+'.json.gz' and href not in seen,'rollup path');seen.add(href)
            q=rollup.parent/href;req(q.stat().st_size<=768*1024 and c['rawBytes']<=768*1024,'rollup chunk cap')
            b=q.read_bytes();req(len(b)==c['bytes'] and sha(b)==c['sha256'],'rollup digest')
            with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz: raw=gz.read(c['rawBytes']+1)
            req(len(raw)==c['rawBytes'] and sha(raw)==c['rawSha256'],'rollup raw digest')
            x=json.loads(raw);req(x['identitySha256']==m['identitySha256'] and len(x['rows'])==c['count'],'rollup identity/count');count+=c['count']
        req(count==r['count'] and seen=={p.relative_to(rollup.parent).as_posix() for p in (rollup.parent/'chunks').glob('*')},'rollup inventory')
    # Producer uses its separate durable stage; browser never needs seed checkpoints.
    shutil.rmtree(d/'checkpoints',ignore_errors=True)
    return m,sha((d/'manifest.json').read_bytes())
def patch(stage):
    a=stage/'src/app.js'; s=stage/'src/static-adapter.js'; rollup=(stage/'data/snapshots/rollups/manifest.json').exists()
    # Both main and independent interval reader use the same immutable URL and exact manifest bytes.
    replace(s,"const date=x=>new Date(x).toISOString();","""const pinnedManifest=new URLSearchParams(location.search).get('manifest');
const pinnedRollups=new URLSearchParams(location.search).get('rollups');
if(!/^[a-f0-9]{64}$/.test(pinnedManifest||''))throw Error('Missing edition manifest pin');
async function pinnedFetch(input,options){
 const r=await fetch(input,options);
 const href=new URL(input,location.href).href;
 const pin=href===url.href?pinnedManifest:href===new URL('rollups/manifest.json',url).href?pinnedRollups:null;
 if(!pin||!r.ok)return r;
 // Bounded before digest, preserve exact response headers for playback reader.
 const reader=r.body.getReader(),blocks=[];let n=0;
 try{for(;;){const {done,value}=await reader.read();if(done)break;n+=value.byteLength;if(n>768*1024)throw Error('Edition manifest budget');blocks.push(value);}}
 finally{try{await reader.cancel()}catch{}reader.releaseLock()}
 const bytes=new Uint8Array(n);let off=0;for(const b of blocks){bytes.set(b,off);off+=b.byteLength}
 if(await sha256(bytes)!==pin)throw Error('Edition manifest digest');
 return new Response(bytes,{status:200,headers:r.headers});
}
const date=x=>new Date(x).toISOString();""")
    st=s.read_text();req(st.count('createPlayback({manifestUrl:url})')==(1 if rollup else 2),'all playback pin anchors')
    s.write_text(st.replace('createPlayback({manifestUrl:url})','createPlayback({manifestUrl:url,fetcher:pinnedFetch})'))
    if rollup:replace(s,'openRollups(manifest,url)','openRollups(manifest,url,{fetcher:pinnedFetch})')
    import_anchor="import {openStatic,"+("staticRollupInterval" if rollup else "staticInterval")+",degrade,showStatus}"
    replace(a,import_anchor,"import {editionSelection,editionEvent} from './edition-bridge.js';\n"+import_anchor)
    replace(a,"let s=await showState(timeline.view(modelNow(),performance.now()));", """const requested=editionSelection();
 if(requested.mode==='archive')timeline.seek(requested.modelMs,modelNow());
 let s=await showState(timeline.view(modelNow(),performance.now()));""")
    replace(a,"pending=true; const snap=await source.select(target);","document.documentElement.dataset.requestedMode=v.mode;document.documentElement.dataset.requestedModel=String(v.ms);pending=true; const snap=await source.select(target);")
    replace(a,"document.documentElement.dataset.staticUtc=String(f.utcMs);","""document.documentElement.dataset.staticUtc=String(f.utcMs);
 document.documentElement.dataset.staticMode=v.mode;document.documentElement.dataset.staticPlaying=String(v.playing);
 editionEvent('view',{mode:v.mode,modelMs:f.modelMs,utcMs:f.utcMs,playing:v.playing});""")
    replace(a,"document.documentElement.dataset.ready='true';","""document.documentElement.dataset.ready='true';
 editionEvent('ready',{mode:lastView.v.mode,modelMs:lastView.v.ms,utcMs:lastView.v.utcMs,playing:lastView.v.playing,identity:source.manifest.identitySha256,coverage:source.manifest.coverage,rollups:source.report?!!source.report(lastView.v.ms):null});""")
    replace(a,"document.documentElement.dataset.ready='limited';","document.documentElement.dataset.ready='limited';editionEvent('failed',{});")
    replace(a,"main().catch(e=>{console.error(e);","main().catch(e=>{console.error(e);editionEvent('failed',{});")
    shutil.copyfile(HERE/'edition-bridge.js',stage/'src/edition-bridge.js')
    allow=read(stage/'module-allowlist.json');allow.append('edition-bridge.js')
    (stage/'module-allowlist.json').write_bytes(pack(sorted(allow)))
    # Q198 test label is retained internally; distinguish edition release in data attribute.
    replace(stage/'index.html','data-static-overlay="'+('Q204' if rollup else 'Q198')+'"','data-static-overlay="Q205"')
def bind(root,fixture,store,bootstrap,expected,head,rollups=None,before_commit=lambda:None):
    root=root.resolve();store=store.resolve()
    req(root not in store.parents and store!=root,'outside repo only')
    req(store.parent.is_dir(),'existing stage parent required')
    # Advisory OS lock is outside deployable site and released by the kernel on exit.
    with open(store.parent/('.'+store.name+'.publish.lock'),'a+b') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        return locked_bind(root,fixture,store,bootstrap,expected,head,rollups,before_commit)
def locked_bind(root,fixture,store,bootstrap,expected,head,rollups,before_commit):
    pin=read(HERE/'source-pin.json')
    req(head==pin['head'],'unverified source commit')
    for r in pin['records']: req(r['match'] and gitblob(root/r['path'])==r['git'],'source mismatch '+r['path'])
    root=root.resolve();store=store.resolve()
    req(root not in store.parents and store!=root,'outside repo only')
    if not store.exists():
        req(bootstrap and expected is None,'explicit bootstrap required')
        store.mkdir(parents=True)
    releases=store/'releases'; releases.mkdir(exist_ok=True)
    pointer=store/'active.json'
    before=pointer.read_bytes() if pointer.exists() else None
    prior=json.loads(before) if before else None
    if prior: req(prior.get('schema')=='living-mars-static-head-v1' and re.fullmatch('[a-f0-9]{64}',prior.get('active','')),'invalid predecessor pointer')
    req((prior is None)==bootstrap,'bootstrap only empty store')
    req(expected==(sha(before) if before else None),'stale predecessor pointer')
    with tempfile.TemporaryDirectory(dir=store,prefix='.stage-') as tmp:
        stage=P(tmp)/'edition'
        builder=root/'docs/research'/('Q-204' if rollups else 'Q-198')/'build.py'
        subprocess.run(['python',str(builder),str(stage),'--repo',str(root),'--fixture',str(fixture)]+(['--rollups',str(rollups)] if rollups else []),check=True,stdout=subprocess.DEVNULL)
        # Q198 links assets for local testing; immutable assembly copies actual leaves.
        (stage/'assets').unlink();shutil.copytree(root/'assets',stage/'assets')
        m,mh=verify_pack(stage);patch(stage)
        if prior:
            old=read(releases/prior['active']/'release.json')
            req(sha((releases/prior['active']/'release.json').read_bytes())==prior['active'],'old descriptor pin')
            req(files(releases/prior['active'])=={**old['files'],'release.json':{'bytes':(releases/prior['active']/'release.json').stat().st_size,'sha256':prior['active']}},'old edition damaged')
            req(old['identity']==m['identitySha256'],'new physics identity requires reviewed separate route')
            req('data/snapshots/rollups/manifest.json' not in old['files'] or rollups,'do not remove previously staged rollup panel')
            req(m['generatedUtc']>old['generatedUtc'],'generation not newer')
            req(m['coverage']['startUtcMs']<=old['coverage']['startUtcMs'] and m['coverage']['endUtcMs']>=old['coverage']['endUtcMs'],'coverage regresses')
        inventory=files(stage)
        req(sum(x['bytes'] for x in inventory.values())<100*1024*1024,'edition size budget')
        req(len(inventory)<2000,'file count budget')
        research={f'Q-205/{n}':sha((HERE/n).read_bytes()) for n in ('build.py','edition-bridge.js','index.html','switcher.mjs')}
        if rollups:research.update({f'Q-204/{n}':sha((HERE.parent/'Q-204'/n).read_bytes()) for n in ('build.py','rollup-reader.mjs','produce.mjs')})
        descriptor={'schema':'living-mars-static-edition-v1','sourceCommit':head,'researchSourceSha256':research,'identity':m['identitySha256'],'manifestSha256':mh,'generatedUtc':m['generatedUtc'],'coverage':m['coverage'],'files':inventory}
        d=pack(descriptor);edition=sha(d)
        (stage/'release.json').write_bytes(d)
        if (releases/edition).exists():
            # Reuse an exact orphan after interruption; never mutate it.
            req(files(releases/edition)==files(stage),'immutable edition damaged')
        else:os.rename(stage,releases/edition)
        # In a local assembly, write pointer last. Deployment transport is deliberately out of scope.
        nxt={'schema':'living-mars-static-head-v1','active':edition,'previous':prior['active'] if prior else None}
        if bootstrap:
            for n in ('index.html','switcher.mjs'): shutil.copyfile(HERE/n,store/n)
            (store/'policy.json').write_bytes(pack({'approvedIdentities':[m['identitySha256']]}))
        before_commit()
        req((pointer.read_bytes() if pointer.exists() else None)==before,'pointer changed before final commit')
        t=store/'.active.incoming';t.write_bytes(pack(nxt));os.replace(t,pointer)
        return {'edition':edition,'previous':nxt['previous'],'pointerSha256':sha(pointer.read_bytes()),'manifestSha256':mh,'identity':m['identitySha256'],'coverage':m['coverage'],'generatedUtc':m['generatedUtc'],'sourceCommit':head,'files':len(inventory),'bytes':sum(x['bytes'] for x in inventory.values())}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('fixture',type=P);a.add_argument('store',type=P);a.add_argument('--root',type=P,default=ROOT);a.add_argument('--bootstrap',action='store_true');a.add_argument('--expected');a.add_argument('--head',required=True);a.add_argument('--rollups',type=P)
    x=a.parse_args();print(json.dumps(bind(x.root,x.fixture,x.store,x.bootstrap,x.expected,x.head,x.rollups),ensure_ascii=False))
