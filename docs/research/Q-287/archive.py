"""Whitelist-only extraction of an already authenticated archive, never execute contents."""
import sys, pathlib, re, stat, zipfile, shutil
ROOT=pathlib.Path
MAX_TOTAL=256*1024*1024
MAX_FILES=36528
LIMITS={'proof.json':16*1024*1024,'index.json':128*1024}
SHARD=re.compile(r'shards/(?:0|[1-9][0-9]{0,4})-[a-f0-9]{64}\.json\Z')
def unpack(archive,dest):
    dest=ROOT(dest)
    if dest.exists():raise ValueError('destination exists')
    with zipfile.ZipFile(archive) as z:
        files=[];seen=set();total=0
        for e in z.infolist():
            name=e.filename
            if e.orig_filename!=name or name in seen:raise ValueError('duplicate or NUL filename')
            seen.add(name)
            mode=(e.external_attr>>16)&0xffff
            typ=stat.S_IFMT(mode)
            if name=='shards/' and e.is_dir():
                if typ not in (0,stat.S_IFDIR) or e.file_size!=0:raise ValueError('unsafe directory')
                continue
            if e.is_dir() or typ not in (0,stat.S_IFREG):raise ValueError('not regular file')
            if name not in LIMITS and not SHARD.fullmatch(name):raise ValueError('non-whitelisted path')
            size=LIMITS.get(name,64*1024)
            if e.flag_bits&1 or e.compress_type not in (zipfile.ZIP_STORED,zipfile.ZIP_DEFLATED):raise ValueError('unsupported ZIP method')
            if not 0<e.file_size<=size:raise ValueError('file size')
            total+=e.file_size
            if total>MAX_TOTAL or len(files)>=MAX_FILES:raise ValueError('archive budget')
            files.append(e)
        if not {'proof.json','index.json'}.issubset(seen) or not any(SHARD.fullmatch(e.filename) for e in files):raise ValueError('required files')
        dest.mkdir(mode=0o700)
        try:
            (dest/'shards').mkdir()
            for e in files:
                with z.open(e) as src,(dest/e.filename).open('xb') as out:
                    remain=e.file_size
                    while remain:
                        data=src.read(min(remain,65536))
                        if not data:raise ValueError('truncated member')
                        out.write(data);remain-=len(data)
                    if src.read(1):raise ValueError('decoded size mismatch')
        except BaseException:
            shutil.rmtree(dest);raise
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: archive.py ZIP NEW_DIRECTORY')
    unpack(sys.argv[1],sys.argv[2])
