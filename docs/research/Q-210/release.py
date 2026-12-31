#!/usr/bin/env python3
"""Candidate artifact assembly. No remote writes; immutable editions and shared pools."""
import argparse, gzip, io, fcntl, hashlib, importlib.util, json, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path as P
H=P(__file__).resolve().parent
ROOT=H.parents[2]
spec=importlib.util.spec_from_file_location('q205', H.parent/'Q-205/build.py')
q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
sha=q.sha; pack=q.pack; read=q.read; req=q.req
HEX=re.compile(r'[a-f0-9]{64}'); GIT=re.compile(r'[a-f0-9]{40}')
MAX_SITE=900_000_000; MAX_FILES=25_000; MAX_PREVIEW=250_000_000; MAX_PREVIEW_FILES=6000; KEEP=3
def safe_rel(s): return isinstance(s,str) and re.fullmatch(r'[A-Za-z0-9_./-]+',s) and not any(not x or x.startswith('.') for x in s.split('/'))
def leaf(p,desc):
    req(p.is_file() and not p.is_symlink() and p.stat().st_nlink==1 and p.stat().st_size==desc['bytes'],'leaf '+str(p.name))
    req(sha(p.read_bytes())==desc['sha256'],'digest '+str(p.name))
def descriptor(p):
    req(set(p)=={'bytes','sha256'} and type(p['bytes'])==int and 0<p['bytes']<=35_000_000 and HEX.fullmatch(p['sha256']),'leaf descriptor')
def inv(dir,allow_nojekyll=False):
    a={}
    for p in sorted(dir.rglob('*')):
        req(not p.is_symlink(),'symlink in deploy')
        if p.is_file():
            r=p.relative_to(dir).as_posix()
            req((safe_rel(r) or allow_nojekyll and r=='.nojekyll') and p.stat().st_nlink==1,'unsafe path '+r)
            a[r]={'bytes':p.stat().st_size,'sha256':sha(p.read_bytes())}
    return a
def put(path,b):
    if path.exists():req(path.is_file() and not path.is_symlink() and path.read_bytes()==b,'immutable conflict '+path.name)
    else:path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(b)
def pointer(store):
    f=store/'active.json'
    if not f.exists():return None
    req(0<f.stat().st_size<=4096,'pointer cap');b=f.read_bytes()
    p=json.loads(b);n=p.get('retained');req(p['schema']=='living-mars-static-head-v1' and isinstance(n,list) and 1<=len(n)<=KEEP and len(n)==len(set(n)) and all(HEX.fullmatch(i) for i in n) and p['active']==n[0] and p['previous']==(n[1] if len(n)>1 else None),'pointer shape')
    return p
def read_edition(store,i):
    req(HEX.fullmatch(i),'edition path')
    f=store/'releases'/i/'release.json';req(0<f.stat().st_size<=768*1024,'descriptor cap');b=f.read_bytes();req(sha(b)==i,'edition digest')
    d=json.loads(b);req(d['schema']=='living-mars-static-edition-v1' and d['poolSchema']=='q210-shared-v1' and GIT.fullmatch(d['sourceCommit']) and HEX.fullmatch(d['identity']) and HEX.fullmatch(d['manifestSha256']),'edition shape')
    fi=d['files'];a=d['sharedAssets'];c=d['sharedChunks']
    req(len(fi)<300 and 0<len(a['files'])<=2000 and 0<len(c)<=3000 and HEX.fullmatch(a['bundle']) and sha(pack(a['files']))==a['bundle'],'bounded pool descriptors')
    for collection in (fi,a['files'],c):
        for r,v in collection.items():req(safe_rel(r),'invalid path');descriptor(v)
    req(all(r.startswith('data/snapshots/chunks/') or r.startswith('data/snapshots/rollups/chunks/') for r in c) and all(v['bytes']<=768*1024 and r.split('/')[-1]==v['sha256']+'.json.gz' for r,v in c.items()),'chunk route')
    req(all(not r.startswith(('assets/','data/snapshots/checkpoints/')) and r not in c for r in fi),'local inventory exclusivity')
    req(sum(v['bytes'] for x in (fi,a['files'],c) for v in x.values())<=120_000_000,'edition logical size')
    for r in ('index.html','src/app.js','src/static-adapter.js','src/edition-bridge.js','data/world.json','data/observation-clock.json','data/snapshots/manifest.json','data/snapshots/rollups/manifest.json'):req(r in fi and fi[r]['bytes']<=768*1024,'required '+r)
    return d
def validate_store(store,strict=True):
    p=pointer(store);req(p is not None,'missing head')
    expected={'active.json','index.html','switcher.mjs','policy.json'}
    id0=None;ds=[]
    for i in p['retained']:
        d=read_edition(store,i);ds.append(d);req(d['identity']==(id0 or d['identity']),'mixed physics');id0=d['identity']
        base=f'releases/{i}/';expected.add(base+'release.json')
        for r,v in d['files'].items():leaf(store/(base+r),v);expected.add(base+r)
        asset=d['sharedAssets']
        for r,v in asset['files'].items():
            rel='shared-assets/'+asset['bundle']+'/'+r;leaf(store/rel,v);expected.add(rel)
        for r,v in d['sharedChunks'].items():
            rel='shared-chunks/'+v['sha256']+'.json.gz';leaf(store/rel,v);expected.add(rel)
        m=read(store/(base+'data/snapshots/manifest.json'));r=read(store/(base+'data/snapshots/rollups/manifest.json'))
        req(d['manifestSha256']==d['files']['data/snapshots/manifest.json']['sha256'] and m['identitySha256']==d['identity'] and m['coverage']==d['coverage'] and m['generatedUtc']==d['generatedUtc'] and r['snapshotManifestSha256']==d['manifestSha256'] and r['identitySha256']==d['identity'] and r['coverage']==d['coverage'],'manifest binding')
        expected_chunks={**{'data/snapshots/'+x['href']:{'bytes':x['bytes'],'sha256':x['sha256']} for t in m['tiers'] for x in t['chunks']},**{'data/snapshots/rollups/'+x['href']:{'bytes':x['bytes'],'sha256':x['sha256']} for x in r['chunks']}}
        req(expected_chunks==d['sharedChunks'],'pool/manifest bijection')
    req(read(store/'policy.json')=={'approvedIdentities':[id0]},'policy identity')
    req(all(ds[i]['generatedUtc']>ds[i+1]['generatedUtc'] and ds[i]['coverage']['endUtcMs']>=ds[i+1]['coverage']['endUtcMs'] and ds[i]['coverage']['startUtcMs']<=ds[i+1]['coverage']['startUtcMs'] for i in range(len(ds)-1)),'retained chronology')
    inventory=inv(store);req(expected<=set(inventory) and (not strict or expected==set(inventory)),'stage inventory')
    req(sum(inventory[n]['bytes'] for n in expected)<=MAX_PREVIEW and len(expected)<=MAX_PREVIEW_FILES,'preview budget')
    return p,ds,expected
def rows_of(store,i):
    d=read_edition(store,i);base=store/'releases'/i/'data/snapshots';m=read(base/'manifest.json');r=read(base/'rollups/manifest.json')
    def data(desc):
        req(type(desc.get('rawBytes'))==int and 0<desc['rawBytes']<=768*1024,'raw decompression budget')
        with gzip.GzipFile(fileobj=io.BytesIO((store/'shared-chunks'/(desc['sha256']+'.json.gz')).read_bytes())) as z:raw=z.read(desc['rawBytes']+1)
        req(len(raw)==desc['rawBytes'] and sha(raw)==desc['rawSha256'],'independent raw digest')
        return json.loads(raw)
    records={};archive={}
    for t in m['tiers']:
        for c in t['chunks']:
            for row in data(c)['records']:
                key=row['modelMs'];req(key not in records or records[key]==row,'tier overlap');records[key]=row
                if t['id']=='archive':archive[key]=row
    rr={}
    for c in r['chunks']:
        for row in data(c)['rows']:
            key=row['modelMs'];req(key not in rr,'duplicate rollup');rr[key]=row
    req(set(records)==set(rr),'rollup exact coverage')
    return records,archive,rr
def overlap(store,prior,new):
    a,aa,ar=rows_of(store,prior);b,_,br=rows_of(store,new)
    cc=set(a)&set(b)
    req(cc and all(a[k]==b[k] and ar[k]==br[k] for k in cc),'historical exact overlap differs')
    epoch=min(aa);daily=[k for k in aa if (k-epoch)%86400000==0]
    req(all(k in b and aa[k]==b[k] for k in daily),'daily history lost')
    return {'commonFramesAndRollups':len(cc),'preservedDaily':len(daily),'oldFrames':len(a),'newFrames':len(b)}
def unpack_for_producer(store,dest):
    p,ds,_=validate_store(store);d=ds[0];req(not dest.exists(),'fresh materialization');dest.mkdir(parents=True)
    base=store/'releases'/p['active']/'data/snapshots';shutil.copyfile(base/'manifest.json',dest/'manifest.json')
    for r,v in d['sharedChunks'].items():
        if not r.startswith('data/snapshots/chunks/'):continue
        rel=r.removeprefix('data/snapshots/');put(dest/rel,(store/'shared-chunks'/(v['sha256']+'.json.gz')).read_bytes())
def verify_source(root,head,git_required=False):
    req(GIT.fullmatch(head),'HEAD shape')
    pin=read(H.parent/'Q-205/source-pin.json')
    for r in pin['records']:req(r['match'] and q.gitblob(root/r['path'])==r['git'],'Q205 immutable source '+r['path'])
    if git_required:
        got=subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip();req(got==head,'checkout head')
        subprocess.run(['git','-C',str(root),'diff','--exit-code','HEAD','--','src','data','assets','index.html','style.css','scripts','docs/research/Q-196','docs/research/Q-197','docs/research/Q-198','docs/research/Q-199','docs/research/Q-204','docs/research/Q-205','docs/research/Q-210'],check=True,stdout=subprocess.DEVNULL)
        req(not subprocess.check_output(['git','-C',str(root),'ls-files','--others','--exclude-standard','--','assets','src','docs/research/Q-210']).strip(),'untracked build inputs')
def patch_pool(stage,bundle):
    # All callers of these asset URLs resolve against the edition document (not module URL).
    count=0
    for p in [stage/'index.html',stage/'style.css',*(stage/'src').iterdir()]:
        if not p.is_file():continue
        s=p.read_text();n=s.count('./assets/')
        if n:p.write_text(s.replace('./assets/','../../shared-assets/'+bundle+'/'));count+=n
    req(count==14,'review asset references before promotion: '+str(count))
    adapter=stage/'src/static-adapter.js'
    q.replace(adapter,' const r=await fetch(input,options);',''' const candidate=new URL(input,location.href);
 const relative=candidate.pathname.slice(new URL('data/snapshots/',location.href).pathname.length);
 const scoped=candidate.origin===location.origin&&candidate.pathname.startsWith(new URL('data/snapshots/',location.href).pathname);
 const chunk=scoped&&/^(?:rollups\\/)?chunks\\/[a-f0-9]{64}\\.json\\.gz$/.test(relative);
 const r=await fetch(chunk?new URL('../../shared-chunks/'+relative.split('/').at(-1),location.href):input,options);''')
def create_release(root,fixture,rollups,store,head,expected,bootstrap=False,git_required=False,before_commit=lambda:None):
    verify_source(root,head,git_required)
    p=pointer(store) if store.exists() else None
    req(bootstrap==(p is None) and expected==(sha((store/'active.json').read_bytes()) if p else None),'stale lease/explicit bootstrap')
    if p:validate_store(store)
    with tempfile.TemporaryDirectory(dir=store.parent,prefix='.edition-') as td:
        stage=P(td)/'edition'
        subprocess.run([sys.executable,str(root/'docs/research/Q-204/build.py'),str(stage),'--repo',str(root),'--fixture',str(fixture),'--rollups',str(rollups)],check=True,stdout=subprocess.DEVNULL)
        (stage/'assets').unlink()
        m,mh=q.verify_pack(stage);q.patch(stage)
        assets=inv(root/'assets');bundle=sha(pack(assets));patch_pool(stage,bundle)
        if p:
            old=read_edition(store,p['active'])
            req(old['identity']==m['identitySha256'] and m['generatedUtc']>old['generatedUtc'] and m['coverage']['endUtcMs']>=old['coverage']['endUtcMs'] and m['coverage']['startUtcMs']<=old['coverage']['startUtcMs'],'new identity or chronology regression')
        pool={}
        for d in [stage/'data/snapshots/chunks',stage/'data/snapshots/rollups/chunks']:
            for f in sorted(d.iterdir()):
                b=f.read_bytes();h=sha(b);req(f.name==h+'.json.gz','pooled chunk name')
                pool[f.relative_to(stage).as_posix()]={'sha256':h,'bytes':len(b)};put(store/'shared-chunks'/f.name,b);f.unlink()
            d.rmdir()
        for r,v in assets.items():leaf(root/'assets'/r,v);put(store/'shared-assets'/bundle/r,(root/'assets'/r).read_bytes())
        sources={f'Q-210/{n}':sha((H/n).read_bytes()) for n in ('release.py','restore.py','produce.mjs')}
        for group,names in {'Q-205':['build.py','switcher.mjs','edition-bridge.js'],'Q-204':['build.py','produce.mjs','rollup-reader.mjs'],'Q-198':['build.py'],'Q-197':['playback.mjs'],'Q-196':['producer.mjs','chromium.mjs']}.items():
            sources.update({f'{group}/{n}':sha((H.parent/group/n).read_bytes()) for n in names})
        d={'schema':'living-mars-static-edition-v1','poolSchema':'q210-shared-v1','sourceCommit':head,'researchSourceSha256':sources,'identity':m['identitySha256'],'manifestSha256':mh,'generatedUtc':m['generatedUtc'],'coverage':m['coverage'],'files':inv(stage),'sharedAssets':{'bundle':bundle,'files':assets},'sharedChunks':pool}
        b=pack(d);i=sha(b);(stage/'release.json').write_bytes(b);dest=store/'releases'/i
        if dest.exists():req(inv(dest)==inv(stage),'immutable edition damaged')
        else:dest.parent.mkdir(parents=True,exist_ok=True);os.rename(stage,dest)
        history=overlap(store,p['active'],i) if p else None
        if bootstrap:
            # Browser switcher keeps Q205 protocol and adds a pool-schema check (new descriptors are never downgraded).
            put(store/'index.html',(H.parent/'Q-205/index.html').read_bytes())
            ss=(H.parent/'Q-205/switcher.mjs').read_text()
            ss=ss.replace("must(d.schema==='living-mars-static-edition-v1'","must(d.poolSchema==='q210-shared-v1'&&d.schema==='living-mars-static-edition-v1'")
            put(store/'switcher.mjs',ss.encode());put(store/'policy.json',pack({'approvedIdentities':[m['identitySha256']]}))
        # Do not mutate an existing deployed directory. 'store' is a scratch copy only.
        headdata={'schema':'living-mars-static-head-v1','active':i,'previous':p['active'] if p else None,'retained':([i]+(p['retained'] if p else []))[:KEEP]}
        req(expected==(sha((store/'active.json').read_bytes()) if (store/'active.json').exists() else None),'pointer changed')
        before_commit()
        # Logical pointer is last committed file. Drop unreferenced paths in this private stage only AFTER pointer.
        tmp=store/'.active.incoming';tmp.write_bytes(pack(headdata));os.replace(tmp,store/'active.json')
        _,_,keep=validate_store(store,strict=False)
        for r in set(inv(store))-keep:(store/r).unlink()
        for pth in sorted((p for p in store.rglob('*') if p.is_dir()),key=lambda p:-len(p.parts)):
            if not any(pth.iterdir()):pth.rmdir()
        p2,ds,keep=validate_store(store)
        return {'edition':i,'headSha256':sha((store/'active.json').read_bytes()),'previous':headdata['previous'],'retained':headdata['retained'],'bundle':bundle,'assetBytes':sum(v['bytes'] for v in assets.values()),'logicalChunkBytes':sum(sum(v['bytes'] for v in d['sharedChunks'].values()) for d in ds),'pooledChunkBytes':sum(f.stat().st_size for f in (store/'shared-chunks').glob('*')),'previewBytes':sum(f.stat().st_size for f in store.rglob('*') if f.is_file()),'files':len(keep),'manifestSha256':mh,'identity':m['identitySha256'],'generatedUtc':m['generatedUtc'],'coverage':m['coverage'],'history':history}
def copy_tree_checked(src,dst):
    a=inv(src,allow_nojekyll=True);req(len(a)<=MAX_FILES and sum(v['bytes'] for v in a.values())<=MAX_SITE,'copy budget');shutil.copytree(src,dst);req(a==inv(dst,allow_nojekyll=True),'copy inventory')
def assemble(root,base,fixture,rollups,prior,out,head,expected,bootstrap=False,git_required=False,before_commit=lambda:None):
    req(not out.exists() and root not in out.resolve().parents and out.resolve()!=root,'fresh external destination')
    base0=inv(base,allow_nojekyll=True)
    req('index.html' in base0 and not (base/'preview/lm09-full').exists(),'base collision')
    with tempfile.TemporaryDirectory(dir=out.parent,prefix='.site-') as td:
        stage=P(td)/'site';copy_tree_checked(base,stage)
        store=stage/'preview/lm09-full';store.parent.mkdir(exist_ok=True)
        if prior:copy_tree_checked(prior,store)
        else:store.mkdir()
        result=create_release(root,fixture,rollups,store,head,expected,bootstrap,git_required,before_commit)
        allfiles=inv(stage,allow_nojekyll=True)
        req(all(allfiles[n]==v for n,v in base0.items()),'base public byte changed')
        req(all(r in base0 or r.startswith('preview/lm09-full/') for r in allfiles),'unexpected site path')
        bytesum=sum(v['bytes'] for v in allfiles.values());req(bytesum<MAX_SITE and len(allfiles)<=MAX_FILES,'whole site budget')
        req(not out.exists(),'output appeared');os.rename(stage,out)
        return dict(result,sourceCommit=head,siteBytes=bytesum,baseBytes=sum(v['bytes'] for v in base0.values()),siteFiles=len(allfiles),baseFiles=len(base0))
if __name__=='__main__':
    a=argparse.ArgumentParser();sub=a.add_subparsers(dest='cmd',required=True)
    v=sub.add_parser('materialize');v.add_argument('store',type=P);v.add_argument('dest',type=P)
    s=sub.add_parser('assemble')
    for n in ('root','base','fixture','rollups','out'):s.add_argument(n,type=P)
    s.add_argument('--head',required=True);s.add_argument('--prior',type=P);s.add_argument('--expected');s.add_argument('--bootstrap',action='store_true');s.add_argument('--git-required',action='store_true')
    x=a.parse_args()
    if x.cmd=='materialize':unpack_for_producer(x.store,x.dest)
    else:print(json.dumps(assemble(x.root.resolve(),x.base.resolve(),x.fixture.resolve(),x.rollups.resolve(),x.prior.resolve() if x.prior else None,x.out.resolve(),x.head,x.expected,x.bootstrap,x.git_required),ensure_ascii=False,indent=2))
