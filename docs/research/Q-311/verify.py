"""Reproduce actual-source recovery and synthetic byte envelopes; no remote writes."""
import argparse,copy,gzip,hashlib,io,json,os,pathlib,re,shutil,subprocess,sys,tempfile,zipfile
sys.dont_write_bytecode=True
from archive import *
ROOT=HERE.parents[2]
SEED={'runId':53249785781,'artifactId':18445349155,'zipBytes':441748,'zipSha256':'a8f1ba17dec0bdf1f6e672484e23fbfb1b8681ed0bf25a4c67edd092f928989e','proofSha256':'4821c6f6a7297edd7846dc9b762565cab46d64a2536b10d488e66c548a556e9f','manifestSha256':'5c2ffb2356a7668b6f5c8a918ff845cdbce7eb4c5a8b85882930977ad4691299','day':224}
APPEND={'runId':53253565718,'artifactId':18447857213,'zipBytes':443932,'zipSha256':'d16a89b67330763bd974c9aae4e19926e36afb9d6ff34f4662c85ce8747b7814','proofSha256':'08074f7540d77987817a461b64eadaf2801aba5a1bfecc4f7d08be73288820a9','manifestSha256':'137ce9d9cd1fa833e770a5ae46d2227f5fca4018a0bc5701744d5a23c6bcbcf6','day':225}
n=0;rejects=[]
def ck(ok,msg):
    global n
    assert ok,msg;n+=1
def reject(name,fn):
    try:fn()
    except (ValueError,AssertionError,KeyError,RuntimeError,FileNotFoundError,zipfile.BadZipFile,EOFError,OSError) as e:
        rejects.append({'name':name,'error':re.sub(r'/tmp/q311-[^/]+','<test-work>',str(e))[:160]});return
    raise AssertionError('accepted '+name)
def assets_from_git():
    files=walk(ROOT/'assets')
    output=subprocess.check_output(['git','-C',str(ROOT),'ls-tree','-r','HEAD','assets']).decode()
    expected={}
    for l in output.splitlines():
        p,n=l.split('\t',1);mode,kind,h=p.split()
        ck(kind=='blob' and mode in ('100644','100755'),'assets git mode');expected[n.removeprefix('assets/')]=h
    ck(set(files)==set(expected),'exact tracked assets')
    for f,b in files.items():
        ck(hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==expected[f],'exact git asset bytes')
    return files
def recovery_check(bundle,pin,raws,pres,assets,wrappers,tmp):
    dest=tmp
    recovered=restore_bundle(bundle,pin,dest)
    total=0
    for r in raws:
        found=walk(dest/'raw'/str(r['pin']['runId']))
        ck(set(found)==set(r['files']),'raw file inventory')
        for k,b in r['files'].items():ck(found[k]==b,'raw exact bytes');total+=len(b)
    for p in pres:
        destdir=dest/'site/docs/research/Q-295'
        ck(regular(dest/'pointers'/f"{p['descriptor']}.json")==p['pointer'],'pointer exact bytes')
        ck(walk(destdir/f"ed-{p['descriptor']}")==p['files'],'descriptor tree exact')
        for k,b in p['pool'].items():ck(regular(destdir/'pool'/k)==b,'pool exact bytes')
    ck(walk(dest/'site/assets')==assets if assets else not (dest/'site/assets').exists(),'exact shared assets')
    for k,b in wrappers.items():ck(regular(dest/'site'/k)==b,'wrapper exact bytes')
    ck(not (dest/'site/docs/research/Q-295/active.json').exists(),'no active pointer restored')
    return recovered,total
def forge_archive(src,target,mutator):
    with zipfile.ZipFile(src) as z:files={i.filename:z.read(i) for i in z.infolist()}
    mutator(files)
    with zipfile.ZipFile(target,'x',compression=zipfile.ZIP_STORED) as z:
        for k,v in files.items():z.writestr(k,v)
    return {'zipSha256':SHA(target.read_bytes()),'manifestSha256':SHA(files['manifest.json']),'bytes':target.stat().st_size}
def synthetic(raw_a,raw_b,pres,assets,wrappers,work):
    """Actual produced ZIP sizes of opaque pseudo-packets with measured maximum
    bytes/day envelope. Not simulated Mars states or a forecast of compression."""
    m,pool,h=blocks.edition(raw_b['rows'],raw_b['q']['history'],raw_identity(raw_b))
    closed=[g for g in m['groups'] if g['entries']==64]
    raw_per_day=max((g['bytes']+63)//64 for g in closed)
    ck(raw_per_day>0,'raw scale')
    # Proof/index leaf metadata overhead: use observed worst raw proof per-day
    # bytes (uncompressed), duplicated in current+previous editions. No assumed
    # gzip ratio for growing metadata.
    metadata=max((len(r['files']['proof.json'])+len(r['files']['index.json'])+len(r['rows'])-1)//len(r['rows']) for r in (raw_a,raw_b))
    daily_record=[];daily_shards=[];fixed_packets=[]
    for p in pres:
        T=p['T']
        fixed=0
        for g in T['groups']:
            n=g['frameCount']
            if n>1 and g['lastModel']-g['firstModel']==(n-1)*86400000:
                daily_record.append((g['bytes']+n-1)//n)
            else:fixed+=g['bytes']
        for d in T['shards']:
            n=max(d['count'])
            if n>1:daily_shards.append((d['bytes']+n-1)//n)
        fixed_packets.append(fixed+T['boot']['bytes'])
    ck(daily_record and daily_shards and fixed_packets,'presentation scale from actual transport')
    record=max(daily_record);surface=max(daily_shards);recent=max(fixed_packets)
    # Shared assets and wrappers include exact compressed payload size; include
    # two complete renderer edition trees without assuming interedition dedup.
    oo=Objects();oo.mapping(assets);oo.mapping(wrappers)
    shared=sum(map(len,oo.blobs.values()))
    renderer=max(sum(len(b) for b in p['files'].values()) for p in pres)
    rows=[]
    for days in [1000,10000]:
      for mult in [1,2,4]:
        # local cap estimate on two raw+two display editions: common historical
        # closed groups once, old/new tails separately; 2 independent window
        # reserves. 1MiB overhead for compression refs/ZIP central directory.
        raw=(days+64)*raw_per_day*mult
        meta=2*(days*metadata*mult)
        hist=(days+64)*(record+surface)*mult
        recent2=2*recent*mult
        fixed=shared+2*renderer
        payload=raw+meta+hist+recent2+fixed
        envelope=payload+1_048_576
        accepted=envelope<=MAX_PACK and 3*envelope<=MAX_STORE
        # Only bounded cases actually create opaque stored ZIP files; larger
        # scenarios must be rejected before allocating bytes or uploading.
        actual=None
        if accepted:
            zpath=work/f'synthetic-{days}-{mult}.zip'
            with zipfile.ZipFile(zpath,'x',compression=zipfile.ZIP_STORED) as z:
                defs={'raw-history':raw,'raw-meta':meta,'display-history':hist,
                      'display-recent':recent2,'fixed-assets-and-renderers':fixed}
                for key,b in defs.items():
                    # Deterministic SHAKE content with exact allocated sizes;
                    # opaque stress objects, cannot be loaded as real backup.
                    i=zipfile.ZipInfo(key+'.bin');i.external_attr=0o100600<<16
                    with z.open(i,'w',force_zip64=True) as f:
                        remain=b;part=0
                        while remain:
                            k=min(remain,1024*1024);f.write(hashlib.shake_256(f'{days}/{mult}/{key}/{part}'.encode()).digest(k));remain-=k;part+=1
            actual=zpath.stat().st_size
            ck(payload<actual<=envelope,'actual synthetic ZIP size within ceiling')
            with zipfile.ZipFile(zpath) as z:
                ck(sum(i.file_size for i in z.infolist())==payload and z.testzip() is None,'synthetic payload CRC')
            zpath.unlink()
        rows.append(dict(modelDays=days,conditionalGrowthMultiplier=mult,rawHistoryBytes=raw,metadataBytes=meta,
                         presentationHistoryBytes=hist,twoDetailedWindowsBytes=recent2,fixedSharedAndTwoRenderers=fixed,
                         conservativeBundleEnvelope=envelope,actualSyntheticZipBytes=actual,
                         threeGenerationTransientPeak=3*envelope,accepted=accepted))
    return dict(rawCompressedPerDayCeiling=raw_per_day,uncompressedRawMetadataPerDayCeiling=metadata,
                presentationRecordPerDayCeiling=record,presentationSurfacePerDayCeiling=surface,
                presentationRecentWindowOneEdition=recent,sharedCompressedAssetsWrappers=shared,
                oneUncompressedRendererCeiling=renderer,rows=rows)
def main(seed,append,stage,old_pointer,new_pointer,old_pin,new_pin,out):
    global n
    a,b=load_raw(seed,SEED),load_raw(append,APPEND);chain(a,b)
    ck(len(a['rows'])==225 and len(b['rows'])==226,'actual lengths')
    for x,y in zip(a['rows'],b['rows']):ck(x==y,'225 common historical rows')
    assets=assets_from_git()
    stage=P(stage)
    p1=release_files(stage,regular(P(old_pointer)),old_pin)
    p2=release_files(stage,regular(P(new_pointer)),new_pin)
    pres=[p1,p2]
    wrappers={}
    for name in ['Q-295','Q-308']:
        p=stage.parent/name/'view'
        if p.exists():
            for f,bb in walk(p).items():wrappers[f'docs/research/{name}/view/{f}']=bb
    # Separate presentation times are intentionally not joined to hosted raw
    # checkpoints. They are two verified local view editions.
    with tempfile.TemporaryDirectory(prefix='q311-') as tmp:
      tmp=P(tmp)
      pa,pb,pc,pd=[tmp/x for x in ('g0.zip','g1.zip','g2.zip','g3.zip')]
      pin0=build_bundle([a],[p1],assets,wrappers,pa)
      pin1=build_bundle([a,b],[p1],assets,wrappers,pb)
      pin2=build_bundle([a,b],pres,assets,wrappers,pc)
      # Deliberately different hypothetical new presentation wrapper byte;
      # no raw change, no actual deployment. To test bounded replacement
      # the synthetic extra wrapper is a distinct harmless text fixture.
      wrappers2={**wrappers,'q311-test-only.txt':b'local retention check; not a new presentation or physics run'}
      pin3=build_bundle([a,b],pres,assets,wrappers2,pd)
      r0,_=recovery_check(pa,pin0,[a],[p1],assets,wrappers,tmp/'restored0')
      r1,_=recovery_check(pb,pin1,[a,b],[p1],assets,wrappers,tmp/'restored1')
      r2,total=recovery_check(pc,pin2,[a,b],pres,assets,wrappers,tmp/'restored2')
      r3,_=recovery_check(pd,pin3,[a,b],pres,assets,wrappers2,tmp/'restored3')
      # Thin proof/archive skips committed asset copies, restoring only from
      # the exact Git checkout asset inventory already independently pinned.
      source_commit=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD']).decode().strip()
      thinpath=tmp/'thin.zip';thin=build_bundle([a,b],pres,assets,wrappers,thinpath,asset_source=source_commit)
      tr=restore_bundle(thinpath,thin,tmp/'thin-restored',git_assets=(source_commit,assets))
      ck(tr['raws'][-1]['rows']==b['rows'] and walk(tmp/'thin-restored/site/assets')==assets,'thin exact raw+assets restore')
      ck(walk(tmp/'thin-restored/site/docs/research/Q-295')==walk(tmp/'restored2/site/docs/research/Q-295'),'thin exact presentation')
      ck(thin['bytes']<pin2['bytes'],'thin saves copies')
      reject('thin missing trusted Git source',lambda:restore_bundle(thinpath,thin,tmp/'thin-missing'))
      reject('thin stale commit',lambda:restore_bundle(thinpath,thin,tmp/'thin-stale',git_assets=('0'*40,assets)))
      badassets=dict(assets);k=next(iter(badassets));badassets[k]=badassets[k]+b'x'
      reject('thin altered Git asset bytes',lambda:restore_bundle(thinpath,thin,tmp/'thin-corrupt',git_assets=(source_commit,badassets)))
      reject('thin missing Git asset',lambda:restore_bundle(thinpath,thin,tmp/'thin-missing-leaf',git_assets=(source_commit,{x:y for x,y in assets.items() if x!=k})))
      # Original Actions ZIPs may now be gone; use only the verified backup
      # restored bytes. No network or original ZIP needed below.
      rr=r2['raws'][-1];identity=raw_identity(rr)
      plans={}
      for label,k,expect in [
        ('expired source and more days',dict(target=226,artifact='expired'),'APPEND_VERIFIED_SUFFIX'),
        ('same day docs-only',dict(target=225,artifact='gone'),'SKIP_DOCS_ONLY_REUSE_VERIFIED_GENERATION'),
        ('same day UI-only',dict(target=225,ui_changed=True),'RENDERER_ONLY_REUSE_VERIFIED_RAW_AND_PRESENTATION_ROWS'),
        ('same day projection changed',dict(target=225,projection_changed=True),'REBUILD_PRESENTATION_FROM_VERIFIED_RAW_AND_FRESH_REQUIRED_ANCHORS'),
        ('stale target',dict(target=224),'STOP_STALE_TARGET'),
        ('corrupt source',dict(target=226,artifact='corrupt'),'STOP_CORRUPT_OR_UNVERIFIED'),
        ('unknown source',dict(target=226,artifact='unknown'),'STOP_CORRUPT_OR_UNVERIFIED')]:
          plans[label]=plan(rr,identity=identity,**k);ck(plans[label]==expect,'plan decision')
      mismatch=copy.deepcopy(identity);mismatch['mathSha256']='0'*64
      plans['identity changed']=plan(rr,225,mismatch);ck(plans['identity changed']=='STOP_IDENTITY_CHANGE_REQUIRES_DECISION','identity stop')
      plans['explicit new identity']=plan(rr,225,mismatch,new_identity_authorized=True);ck(plans['explicit new identity']=='COLD_NEW_IDENTITY_SEPARATE_TRACK','new identity separate')
      plans['all raw copies missing']=plan(None,226,identity);ck(plans['all raw copies missing']=='COLD_STAGE_NO_COMPATIBLE_PROOF_KEEP_OLD_PRESENTATION','cold staging only')
      corrupt=tmp/'corrupt.zip';data=pc.read_bytes();corrupt.write_bytes(data[:-1]+bytes([data[-1]^1]))
      reject('altered container vs trusted pin',lambda:restore_bundle(corrupt,pin2,tmp/'reject0'))
      def missing(files):files.pop(next(x for x in files if x.startswith('objects/')))
      missingpath=tmp/'missing.zip';missingpin=forge_archive(pc,missingpath,missing)
      reject('missing object even with repinned container',lambda:restore_bundle(missingpath,missingpin,tmp/'reject1'))
      def extra(files):files['objects/'+'0'*64]=b'bad'
      extrapath=tmp/'extra.zip';extrapin=forge_archive(pc,extrapath,extra)
      reject('unexpected object repinned',lambda:restore_bundle(extrapath,extrapin,tmp/'reject2'))
      reject('refuse overwrite restored destination',lambda:restore_bundle(pc,pin2,tmp/'restored2'))
      bad=copy.deepcopy(b);bad['rows'][224]=b'changed'
      reject('rewritten historical raw row',lambda:chain(a,bad))
      reject('wrong raw parent order',lambda:chain(b,a))
      reject('wrong presentation descriptor',lambda:release_files(stage,p1['pointer'],'0'*64))
      # Local transactional retention: staging interruption preserves old
      # current + previous; prune only known verified unreachable copy.
      store=LocalStore(tmp/'store')
      s0=store.publish(pa,pin0,[]);s1=store.publish(pb,pin1,[pin0])
      oldcat=[pin1,pin0];ck(store.catalog()==oldcat,'second commit')
      reject('interrupt before catalog commit',lambda:store.publish(pc,pin2,oldcat,interrupt=True))
      ck(store.catalog()==oldcat,'interrupted prior unchanged')
      store.check(pin1);store.check(pin0);store.check(pin2)
      reject('no silent overwrite of interrupted candidate',lambda:store.publish(pc,pin2,oldcat))
      reject('cannot prune reachable previous',lambda:store.prune(pin0,oldcat))
      store.prune(pin2,oldcat)
      s2=store.publish(pc,pin2,oldcat);newcat=[pin2,pin1]
      ck(store.catalog()==newcat,'third committed')
      ck(s2['eligibleLocalPrune']==[pin0['zipSha256']+'.zip'],'only unreachable prior eligible')
      store.prune(pin0,newcat)
      ck(store.payload()==pin1['bytes']+pin2['bytes'],'two bundles physically retained')
      reject('stale writer',lambda:store.publish(pd,pin3,oldcat))
      tiny=LocalStore(tmp/'smallstore',cap=pin0['bytes']+pin1['bytes']-1);tiny.publish(pa,pin0,[])
      reject('gross physical cap before new write',lambda:tiny.publish(pb,pin1,[pin0]))
      ck(tiny.payload()==pin0['bytes'] and tiny.catalog()==[pin0],'cap leaves old')
      # fsync failure *after* rename may already have changed the catalog.
      # Explicitly reconcile against two previously trusted possible states.
      post=LocalStore(tmp/'postrename');post.publish(pa,pin0,[])
      reject('postrename directory fsync ambiguity',lambda:post.publish(pb,pin1,[pin0],postrename_fault=True))
      ck(post.reconcile([[pin0],[pin1,pin0]])==[pin1,pin0],'reconcile observed new catalog and verified bytes')
      reject('untrusted reconciliation choice',lambda:post.reconcile([[pin0]]))
      # Simulated loss of newest backup: previous remains exact but current
      # cannot be silently promoted. This is a local recovery drill only.
      store.check(pin1);store.check(pin2)
      (store.root/(pin2['zipSha256']+'.zip')).unlink()
      reject('current durable bundle missing',lambda:store.check(pin2))
      store.check(pin1);ck(store.catalog()==newcat,'do not silently rewrite pointer on loss')
      # independently pinned prior raw append available in older backup.
      prior=restore_bundle(store.root/(pin1['zipSha256']+'.zip'),pin1,tmp/'prior-recovery')
      ck(prior['raws'][-1]['rows']==b['rows'],'prior recovered same hosted tip')
      q=[storage_guard(None,pin2['bytes']),storage_guard(100_000_000,pin2['bytes'],20_000_000,True),storage_guard(390_000_000,pin2['bytes'],0,True)]
      ck([x['allowed'] for x in q]==[False,True,False],'transient account budget guard')
      scale=synthetic(a,b,pres,assets,wrappers,tmp)
      # Source files of raw presentations retained independent; preserve exact
      # closed block SHA and old tail unchanged across generations.
      ga=r2['manifest']['raws'][0]['groups'];gb=r2['manifest']['raws'][1]['groups']
      common=[x for x,y in zip(ga,gb) if x==y]
      ck(len(common)==3,'three closed raw blocks shared')
      pres_reuse=set(p1['pool'])&set(p2['pool'])
      for f in pres_reuse:ck(p1['pool'][f]==p2['pool'][f],'exact shared presentation leaf')
      result=dict(status='PASS',scope='actual hosted seed+append raw, separately produced local verified presentation editions; no paired production release or remote writes',
        sourceCommit=subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD']).decode().strip(),
        rawPins=[SEED,APPEND],commonHistoryRows=225,newRawBytes=len(b['rows'][-1]),rawRestoredBytes=total,
        commonRawBlocks=len(common),commonRawStoredBytes=sum(x['ref']['bytes'] for x in common),
        presentation=[dict(descriptor=p['descriptor'],generatedUtc=p['meta']['generatedUtc'],pointerSha256=SHA(p['pointer']),
            files=len(p['files']),fileBytes=sum(map(len,p['files'].values())),poolFiles=len(p['pool']),poolBytes=sum(map(len,p['pool'].values()))) for p in pres],
        sharedPresentationPoolFiles=len(pres_reuse),sharedPresentationPoolBytes=sum(len(p1['pool'][x]) for x in pres_reuse),
        assetsFiles=len(assets),assetsBytes=sum(map(len,assets.values())),wrapperFiles=len(wrappers),
        bundles=[pin0,pin1,pin2,pin3],thinGitPinnedBundle=thin,thinGitSourceCommit=source_commit,thinSavedBytes=pin2['bytes']-thin['bytes'],storeCommitPeak=s2['peakBytes'],retainedTwoBytes=pin1['bytes']+pin2['bytes'],
        plans=plans,quotaCases=q,synthetic=scale,rejects=rejects,checks=n)
      P(out).write_text(json.dumps(result,indent=2)+'\n')
      print('PASS',n,'checks',len(rejects),'rejects',pin2['bytes'],'bytes latest bundle')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for arg in ['seed','append','stage','old_pointer','new_pointer','old_descriptor','new_descriptor','out']:p.add_argument(arg)
    main(*vars(p.parse_args()).values())
