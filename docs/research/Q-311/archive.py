"""Q311 local backup and recovery; no HTTP, Git, Actions, or Pages writes.
External trusted pins are REQUIRED; a self-declared archive hash is not trust.
"""
import contextlib,fcntl,gzip,hashlib,importlib.util,io,json,os,pathlib,re,shutil,stat,tempfile,zipfile,sys
P=pathlib.Path
HERE=P(__file__).resolve().parent
sys.dont_write_bytecode=True
spec=importlib.util.spec_from_file_location('rawblocks',HERE.parent/'Q-307/blocks.py')
blocks=importlib.util.module_from_spec(spec);spec.loader.exec_module(blocks)
assert hashlib.sha256((HERE.parent/'Q-307/blocks.py').read_bytes()).hexdigest()=='e0a1d2156012a9d48a8c6571a2967dedf33fffff1350fe7b152b4765ac2d7b21'
SHA=lambda x:hashlib.sha256(x).hexdigest()
HEX=re.compile(r'[a-f0-9]{64}\Z')
MAX_PACK=120_000_000  # project policy, not provider limit
MAX_STORE=400_000_000
MAX_EXPANDED=400_000_000
MAX_FILES=30000
MAX_FILE=32*1024*1024
IDENTITY_KEYS=('worldSha256','clockSha256','engineSha256','mathSha256','producerRuntime')
TRUST_KEYS=('repository','repositoryId','workflowId','workflowPath','branch','series','baseSha','compatEpoch','trustDigest')
def need(ok,msg):
    if not ok:raise ValueError(msg)
def jd(x):return json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode()
def jload(b):
    def pairs(xs):
        d={}
        for k,v in xs:
            need(k not in d,'duplicate JSON key');d[k]=v
        return d
    return json.loads(b,object_pairs_hook=pairs,parse_constant=lambda x:(_ for _ in ()).throw(ValueError('nonfinite JSON')))
def safe(rel):
    need(isinstance(rel,str) and len(rel)<=512 and re.fullmatch(r'[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)*',rel) is not None
         and not any(x in ('.','..') for x in rel.split('/')),'unsafe path')
    return rel
def regular(p,cap=MAX_FILE):
    st=p.lstat();need(stat.S_ISREG(st.st_mode) and 0<st.st_size<=cap,'not regular bounded file: '+str(p))
    b=p.read_bytes();need(len(b)==st.st_size,'read changed');return b
def walk(root):
    need(root.is_dir() and not root.is_symlink(),'directory')
    out={}
    for p in sorted(root.rglob('*')):
        need(not p.is_symlink(),'symlink in input')
        if p.is_file():out[safe(p.relative_to(root).as_posix())]=regular(p)
        elif not p.is_dir():raise ValueError('special file')
    return out
def gzdecode(b,n):
    need(0<n<=MAX_FILE,'decoded member cap')
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as z:
        a=z.read(n+1);need(len(a)==n and z.read(1)==b'','gzip length')
    return a
def read_zip(path,expected,cap=MAX_PACK):
    b=regular(P(path),cap);need(HEX.fullmatch(expected) and SHA(b)==expected,'trusted container digest')
    return zipfile.ZipFile(io.BytesIO(b)),len(b)
def zipfiles(z,totalcap=MAX_EXPANDED):
    result={};total=0
    for i in z.infolist():
        n=i.filename;need(i.orig_filename==n and n not in result,'duplicate or NUL filename')
        mode=stat.S_IFMT(i.external_attr>>16)
        need(not i.is_dir() and mode in (0,stat.S_IFREG) and not i.flag_bits&1 and i.compress_type in (zipfile.ZIP_STORED,zipfile.ZIP_DEFLATED),'unsafe container member')
        safe(n);need(0<i.file_size<=MAX_FILE,'member cap')
        total+=i.file_size;need(total<=totalcap and len(result)<MAX_FILES,'expanded container cap')
        a=z.read(i);need(len(a)==i.file_size,'decoded length');result[n]=a
    return result
def validate_raw(files,pin):
    pf=files['proof.json'];idx=files['index.json'];q=jload(pf);m=jload(idx)
    need(SHA(pf)==pin['proofSha256'] and SHA(idx)==pin['manifestSha256']==q['manifestSha256'],'raw authority')
    need(q['schema']=='living-mars-checkpoint-shadow-v1' and m['schema']=='living-mars-checkpoints-v1','raw schema')
    need(q['runId']==pin['runId'] and q['lastCompletedDay']==m['lastCompletedDay']==pin['day'],'raw run/day')
    need(q['runAttempt']==1 and q['event']=='push' and q['generatedUtc']==m['generatedUtc'],'raw lineage')
    h=q['history'];need(len(h)==pin['day']+1 and 0<len(h)<=36526,'daily count')
    hs=[];rows=[]
    for n,r in enumerate(h):
        name='shards/'+str(n)+'-'+r['sha256']+'.json'
        need(r['href']==name and r['day']==n and HEX.fullmatch(r['sha256']),'daily path')
        b=files[name];need(0<len(b)<=65536 and len(b)==r['bytes'] and SHA(b)==r['sha256'],'daily bytes')
        need(jload(b)['day']==n,'daily day')
        hs.append(name);rows.append(b)
    need(set(files)==set(hs)|{'proof.json','index.json'},'raw exact whitelist')
    for s in m['shards']:
        need(0<=s['day']<len(h) and s['href']==h[s['day']]['href'] and s['sha256']==h[s['day']]['sha256'],'index anchor')
    return q,m,rows
def load_raw(path,pin):
    # The original ZIP SHA is authenticated separately, not remade by backup.
    z,n=read_zip(path,pin['zipSha256'],4*1024*1024)
    with z:files=zipfiles(z,32*1024*1024)
    q,m,rows=validate_raw(files,pin)
    need(n==pin['zipBytes'],'source ZIP size')
    return dict(pin=pin,files=files,q=q,m=m,rows=rows)
def raw_identity(r):
    return {k:r['m'][k] for k in IDENTITY_KEYS}|{'trust':{k:r['q'][k] for k in TRUST_KEYS}}
def chain(a,b):
    need(raw_identity(a)==raw_identity(b),'raw identity mismatch')
    p=b['q']['parent'];x=a['pin']
    need(p is not None and p['runId']==x['runId'] and p['artifactDigest']=='sha256:'+x['zipSha256']
         and p['artifactId']==x['artifactId'] and p['manifestSha256']==x['manifestSha256'] and p['day']==x['day'],'raw parent mismatch')
    need(b['pin']['day']>a['pin']['day'] and b['rows'][:len(a['rows'])]==a['rows'],'historical rewrite')
def transport(b):
    prefix=b'export const TRANSPORT=Object.freeze(';suffix=b');\n'
    need(b.startswith(prefix) and b.endswith(suffix),'transport envelope')
    raw=b[len(prefix):-len(suffix)]
    return jload(raw),raw
def release_files(root,pointer_bytes,descriptor_pin):
    """Read Q295/Q301 style immutable presentation with distinct trusted pin.
    Keep pointer byte-for-byte, not an active-source write."""
    ptr=jload(pointer_bytes);need(ptr['schema']=='living-mars-active-release-v1','pointer schema')
    rel='ed-'+descriptor_pin
    need(HEX.fullmatch(descriptor_pin) and ptr['descriptorSha256']==descriptor_pin and ptr['release']==rel,'descriptor authority')
    r=root/rel;files=walk(r)
    desc=files['release.json'];need(SHA(desc)==descriptor_pin,'descriptor digest');d=jload(desc)
    need(d['schema']=='living-mars-rollover-release-v1' and d['identity']==ptr['identity'] and d['generatedUtc']==ptr['generatedUtc'] and d['coverage']['endUtcMs']==ptr['end'],'release identity')
    expected={}
    for f in d['files']:
        n=safe(f['path']);need(n not in expected,'duplicate release file')
        expected[n]=f;need(n in files and len(files[n])==f['bytes'] and SHA(files[n])==f['sha256'],'descriptor member')
    need(set(files)==set(expected)|{'release.json'},'unexpected release file')
    need(SHA(files['style.css'])==d['cssSha256'],'style pin')
    T,t=transport(files['src/transport-pin.mjs'])
    need(SHA(t)==d['transportSha256'] and T['identity']==d['identity'] and T['sourceCommit']==d['sourceCommit'] and T['projectedRowsSha256']==d['projectedRowsSha256'] and T['end']==ptr['end'] and T['poolSchema']=='living-mars-shared-pool-v1','transport pin')
    pool={};groups=[T['boot'],*T['shards'],*T['groups']]
    for f in groups:
        n=safe(f['file']);need(re.fullmatch(r'(?:boot|daily|group)-[a-f0-9]{64}\.bin',n) and n.endswith(f['sha256']+'.bin'),'pool name')
        b=regular(root/'pool'/n);need(len(b)==f['bytes'] and SHA(b)==f['sha256'],'pool bytes')
        if n in pool:need(pool[n]==b,'pool conflict')
        pool[n]=b
    boot=jload(gzdecode(pool[T['boot']['file']],T['boot']['rawBytes']))
    need(boot['meta']['identitySha256']==d['identity'] and boot['meta']['generatedUtc']==d['generatedUtc'] and boot['meta']['coverage']==d['coverage'],'boot identity')
    return dict(pointer=pointer_bytes,descriptor=descriptor_pin,files=files,pool=pool,T=T,meta=d)
class Objects:
    def __init__(self):self.blobs={}
    def add(self,b,compress=True):
        need(0<len(b)<=MAX_FILE,'object raw cap')
        c=gzip.compress(b,compresslevel=9,mtime=0) if compress else b
        enc='gzip' if len(c)<len(b) else 'raw'
        if enc=='raw':c=b
        h=SHA(c)
        if h in self.blobs:need(self.blobs[h]==c,'object hash collision')
        self.blobs[h]=c
        return {'object':h,'bytes':len(c),'codec':enc,'rawBytes':len(b),'rawSha':SHA(b)}
    def mapping(self,files):return {safe(n):self.add(b) for n,b in sorted(files.items())}
def getobj(o,r):
    h=r['object'];need(HEX.fullmatch(h) and h in o,'missing object')
    b=o[h];need(len(b)==r['bytes'] and SHA(b)==h,'stored object hash')
    need(r['codec'] in ('raw','gzip'),'object codec')
    a=gzdecode(b,r['rawBytes']) if r['codec']=='gzip' else b
    need(len(a)==r['rawBytes'] and SHA(a)==r['rawSha'],'decoded object digest')
    return a
def raw_pack(r,obj):
    m,pool,pin=blocks.edition(r['rows'],r['q']['history'],raw_identity(r))
    groups=[]
    for g in m['groups']:
        groups.append({'meta':g,'ref':obj.add(pool[g['sha256']],compress=False)})
    return {'pin':r['pin'],'blockManifestPin':pin,'identity':raw_identity(r),'groups':groups,
            'proof':obj.add(r['files']['proof.json']),'index':obj.add(r['files']['index.json'])}
def raw_unpack(r,o):
    q=getobj(o,r['proof']);idx=getobj(o,r['index']);proof=jload(q)
    m={'schema':'living-mars-raw-block-research-v1','identity':r['identity'],'tip':r['pin']['day'],'groups':[g['meta'] for g in r['groups']]}
    pool={g['meta']['sha256']:getobj(o,g['ref']) for g in r['groups']}
    rows=blocks.restore(m,pool,proof['history'],r['blockManifestPin'],r['identity'])
    files={'proof.json':q,'index.json':idx}
    for h,b in zip(proof['history'],rows):files[h['href']]=b
    q,m,rows=validate_raw(files,r['pin'])
    v=dict(pin=r['pin'],files=files,q=q,m=m,rows=rows)
    need(raw_identity(v)==r['identity'],'raw backup identity')
    return v
def build_bundle(raws,presents,assets,wrappers,path,asset_source=None):
    need(1<=len(raws)<=2 and len(presents)<=2,'bounded retention count')
    if len(raws)==2:chain(*raws)
    obj=Objects()
    pres=[]
    for p in presents:
        pres.append(dict(descriptor=p['descriptor'],pointer=obj.add(p['pointer']),files=obj.mapping(p['files']),pool=obj.mapping(p['pool'])))
    if len(presents)==2:
        need(presents[0]['meta']['identity']==presents[1]['meta']['identity'] and presents[0]['meta']['generatedUtc']<presents[1]['meta']['generatedUtc'],'presentation lineage')
    m=dict(schema='lm-local-recovery-v1',scope='independent raw and presentation retention tracks; no joint deployment authority',
           raws=[raw_pack(r,obj) for r in raws],presentations=pres,assets=obj.mapping(assets if asset_source is None else {}),wrappers=obj.mapping(wrappers))
    if asset_source is not None:
        need(re.fullmatch(r'[a-f0-9]{40}',asset_source),'trusted Git asset source commit')
        m['assetSource']={'commit':asset_source,'files':{safe(n):{'bytes':len(b),'sha256':SHA(b)} for n,b in sorted(assets.items())}}
        # No duplicated committed asset content in a thin pack.
    mbytes=jd(m)
    total=len(mbytes)+sum(len(b) for b in obj.blobs.values())
    need(total<=MAX_PACK,'preflight pack cap')
    path=P(path);need(not path.exists(),'candidate already exists')
    with zipfile.ZipFile(path,'x',compression=zipfile.ZIP_STORED) as z:
        for n,b in [('manifest.json',mbytes),*((f'objects/{h}',obj.blobs[h]) for h in sorted(obj.blobs))]:
            i=zipfile.ZipInfo(n);i.external_attr=0o100600<<16;z.writestr(i,b)
    size=path.stat().st_size
    need(size<=MAX_PACK,'actual pack cap')
    return dict(zipSha256=SHA(regular(path,MAX_PACK)),manifestSha256=SHA(mbytes),bytes=size,
                objects=len(obj.blobs),objectBytes=sum(map(len,obj.blobs.values())),manifestBytes=len(mbytes))
def refs(m):
    # recursively enumerate exact references; unknown objects are not allowed.
    if isinstance(m,dict):
        if 'object' in m:
            need(set(m)=={'object','bytes','codec','rawBytes','rawSha'},'object ref schema')
            yield m
        else:
            for v in m.values():yield from refs(v)
    elif isinstance(m,list):
        for v in m:yield from refs(v)
def put(dest,rel,b):
    f=dest/safe(rel);f.parent.mkdir(parents=True,exist_ok=True)
    if f.exists():need(regular(f)==b,'different shared leaf')
    else:f.write_bytes(b)
def restore_bundle(path,pin,dest,git_assets=None):
    # Never overwrite existing files; restore in a new staging directory.
    dest=P(dest);need(not dest.exists(),'destination exists')
    z,n=read_zip(path,pin['zipSha256'])
    with z:files=zipfiles(z)
    need(n==pin['bytes'],'backup container size')
    raw_m=files.pop('manifest.json');need(SHA(raw_m)==pin['manifestSha256'],'trusted manifest')
    m=jload(raw_m);need(m['schema']=='lm-local-recovery-v1' and 1<=len(m['raws'])<=2 and len(m['presentations'])<=2,'backup schema')
    o={}
    for n,b in files.items():
        h=n.removeprefix('objects/');need(n=='objects/'+h and HEX.fullmatch(h) and SHA(b)==h,'object inventory')
        o[h]=b
    rs=list(refs(m));need(set(o)=={r['object'] for r in rs},'unreachable/missing objects')
    need(sum(r['rawBytes'] for r in rs)<=MAX_EXPANDED,'decoded reference budget')
    raws=[raw_unpack(r,o) for r in m['raws']]
    if len(raws)==2:chain(*raws)
    external_assets={}
    if 'assetSource' in m:
        need(not m['assets'] and git_assets is not None,'thin archive requires trusted exact Git source')
        commit,external_assets=git_assets;spec=m['assetSource']
        need(commit==spec['commit'] and set(external_assets)==set(spec['files']),'wrong Git asset source or inventory')
        for n,b in external_assets.items():
            r=spec['files'][n];need(len(b)==r['bytes'] and SHA(b)==r['sha256'],'wrong Git asset content')
        need(sum(map(len,external_assets.values()))+sum(r['rawBytes'] for r in rs)<=MAX_EXPANDED,'Git asset decoded budget')
    dest.mkdir()
    try:
        for r in raws:
            for n,b in r['files'].items():put(dest,'raw/'+str(r['pin']['runId'])+'/'+n,b)
        root=dest/'site/docs/research/Q-295'
        for p in m['presentations']:
            d=p['descriptor'];need(HEX.fullmatch(d),'presentation pin')
            for n,r in p['files'].items():put(root,'ed-'+d+'/'+safe(n),getobj(o,r))
            for n,r in p['pool'].items():put(root,'pool/'+safe(n),getobj(o,r))
            pbytes=getobj(o,p['pointer']);put(dest,'pointers/'+d+'.json',pbytes)
            recovered=release_files(root,pbytes,d)
            need(set(recovered['pool'])==set(p['pool']),'pool exact inventory')
        for n,r in m['assets'].items():put(dest,'site/assets/'+safe(n),getobj(o,r))
        for n,b in external_assets.items():put(dest,'site/assets/'+safe(n),b)
        for n,r in m['wrappers'].items():put(dest,'site/'+safe(n),getobj(o,r))
        # Never create active.json. Caller must perform own authorized promotion.
    except BaseException:
        shutil.rmtree(dest);raise
    return dict(manifest=m,raws=raws,objects=len(o),objectBytes=sum(map(len,o.values())))
def plan(current,target,identity,projection_changed=False,ui_changed=False,artifact='gone',new_identity_authorized=False):
    """No numerical computation. Pure decisions after verified recovery.
    Corruption/unknown is a hard stop, not cold fallback."""
    need(artifact in ('verified','gone','expired','missing','corrupt','unknown'),'artifact status')
    if artifact in ('corrupt','unknown'):return 'STOP_CORRUPT_OR_UNVERIFIED'
    if current is None:return 'COLD_STAGE_NO_COMPATIBLE_PROOF_KEEP_OLD_PRESENTATION'
    if raw_identity(current)!=identity:
        return 'COLD_NEW_IDENTITY_SEPARATE_TRACK' if new_identity_authorized else 'STOP_IDENTITY_CHANGE_REQUIRES_DECISION'
    day=current['pin']['day']
    if target<day:return 'STOP_STALE_TARGET'
    if target>day:return 'APPEND_VERIFIED_SUFFIX'
    if projection_changed:return 'REBUILD_PRESENTATION_FROM_VERIFIED_RAW_AND_FRESH_REQUIRED_ANCHORS'
    if ui_changed:return 'RENDERER_ONLY_REUSE_VERIFIED_RAW_AND_PRESENTATION_ROWS'
    return 'SKIP_DOCS_ONLY_REUSE_VERIFIED_GENERATION'
def storage_guard(used,candidate,other_inflight=0,confirmed=False):
    """Conservative local plan for transient Actions upload, not a billing API."""
    if not confirmed or used is None:return {'allowed':False,'reason':'UNKNOWN_ACCOUNT_SHARED_USAGE_OR_NO_HARD_STOP'}
    need(all(isinstance(x,int) and x>=0 for x in [used,candidate,other_inflight]),'quota inputs')
    estimated=candidate+int(candidate*.02)+1_048_576
    peak=used+estimated+other_inflight
    # Provider documented Free 500MB; project policy reserves 100MB.
    return {'allowed':peak<=400_000_000,'projectCeiling':400_000_000,'estimatedNew':estimated,'peak':peak,'reason':'reserve included; recheck actual before each upload'}
def fsync_dir(path):
    fd=os.open(path,os.O_RDONLY)
    try:os.fsync(fd)
    finally:os.close(fd)
class LocalStore:
    """Disposable local-only rolling backup store; caller supplies trusted pins.
    Retains two verified ZIP generations and candidate until commit. No remote deletion."""
    def __init__(self,root,cap=MAX_STORE):
        self.root=P(root);self.root.mkdir(exist_ok=True);self.cap=cap
    @contextlib.contextmanager
    def lock(self):
        with (self.root/'.lock').open('a+b') as f:
            fcntl.flock(f,fcntl.LOCK_EX);yield
    def catalog(self):
        p=self.root/'catalog.json'
        if not p.exists():return []
        x=jload(regular(p));need(isinstance(x,list) and len(x)<=2,'catalog schema')
        return x
    def payload(self):
        return sum(p.stat().st_size for p in self.root.glob('*.zip'))
    def check(self,entry):
        f=self.root/(entry['zipSha256']+'.zip')
        with tempfile.TemporaryDirectory() as t:restore_bundle(f,entry,P(t)/'check')
    def publish(self,path,pin,expected_catalog,interrupt=False,postrename_fault=False):
        with self.lock():
            current=self.catalog();need(current==expected_catalog,'stale catalog')
            for e in current:self.check(e)
            if current and current[0]==pin:return {'status':'SKIP_IDENTICAL','retained':current}
            f=self.root/(pin['zipSha256']+'.zip')
            need(not f.exists(),'unreconciled candidate or unknown file')
            # Count physical copies, not dedup across independent ZIPs.
            need(self.payload()+pin['bytes']<=self.cap,'store cap before staging')
            need(regular(P(path),MAX_PACK) and SHA(P(path).read_bytes())==pin['zipSha256'],'source pin')
            with P(path).open('rb') as src, f.open('xb') as dst:
                shutil.copyfileobj(src,dst);dst.flush();os.fsync(dst.fileno())
            fsync_dir(self.root);self.check(pin)
            if interrupt:raise RuntimeError('interruption before catalog commit; old intact')
            nextcat=[pin,*current][:2]
            fd,tmp=tempfile.mkstemp(prefix='catalog-',dir=self.root)
            with os.fdopen(fd,'wb') as w:w.write(jd(nextcat));w.flush();os.fsync(w.fileno())
            os.replace(tmp,self.root/'catalog.json')
            try:
                if postrename_fault:raise OSError('injected directory fsync failure after rename')
                fsync_dir(self.root)
            except OSError as e:
                # The rename may already have committed; never report failure
                # as proof of the old pointer. Explicit reconcile required.
                observed=self.catalog()
                raise RuntimeError('POSTRENAME_AMBIGUOUS: reconcile observed '+str([x['zipSha256'] for x in observed])) from e
            return {'status':'COMMITTED','retained':nextcat,'peakBytes':self.payload(),
                    'eligibleLocalPrune':[e['zipSha256']+'.zip' for e in current if e not in nextcat]}
    def prune(self,known_pin,expected_catalog):
        # Local disposable test store only: supplied known candidate pin, no
        # auto cleanup of unknown files or other tools' data.
        with self.lock():
            current=self.catalog();need(current==expected_catalog and known_pin not in current,'reachable or stale prune')
            for e in current:self.check(e)
            self.check(known_pin)
            (self.root/(known_pin['zipSha256']+'.zip')).unlink();fsync_dir(self.root)
    def reconcile(self,allowed_catalogs):
        # Caller supplies authoritative allowed old/new catalogs, not merely
        # whatever local bytes currently say. Unknown files remain counted.
        with self.lock():
            observed=self.catalog()
            need(observed in allowed_catalogs,'untrusted observed catalog')
            for e in observed:self.check(e)
            fsync_dir(self.root)
            return observed
