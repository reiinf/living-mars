#!/usr/bin/env python3
"""Verify complete Git tree metadata cryptographically and optional exact staged base."""
import argparse,gzip,hashlib,json
from collections import defaultdict
from pathlib import Path as P,PurePosixPath
H=P(__file__).resolve().parent
HEAD='56c34e324d7e97368d37b86c527acb4a57a7387c';TREE='8c54c3d39a40ed98bc221eb9ac122703a3136638'
ROOTS={'.nojekyll','index.html','style.css','src','assets','data','docs','scripts','tests','README.md','CHANGELOG.md','GDD.md','package.json','CNAME','404.html','favicon.ico','robots.txt','sitemap.xml','LICENSE'}
def digest(kind,b):
    return hashlib.sha1(f'{kind} {len(b)}\0'.encode()+b).hexdigest()
def expected():
    d=json.loads(gzip.decompress((H/'source-tree.json.gz').read_bytes()));assert d['head']==HEAD and d['tree']==TREE
    dirs=defaultdict(list);children={}
    for path,mode,sha,size in d['entries']:
        assert path not in children and mode in ('040000','100644','100755') and len(sha)==40
        children[path]=mode,sha,size
        p=PurePosixPath(path);dirs[str(p.parent) if str(p.parent)!='.' else ''].append((p.name,mode,sha))
    for directory,ls in dirs.items():
        b=b''.join((mode.lstrip('0')+' '+name).encode()+b'\0'+bytes.fromhex(sha) for name,mode,sha in sorted(ls,key=lambda x:(x[0]+('/' if x[1]=='040000' else '')).encode()))
        assert digest('tree',b)==(children[directory][1] if directory else TREE),directory
    assert len(dirs)==431 and len(children)==5482
    files={p:(sha,size) for p,(mode,sha,size) in children.items() if mode in ('100644','100755') and p.split('/')[0] in ROOTS and not p.startswith('data/checkpoints/')}
    assert len(files)==5040
    return files
def verify_base(base,prefix=False):
    f=expected()
    actual={p.relative_to(base).as_posix():p for p in base.rglob('*') if p.is_file() and not p.relative_to(base).as_posix().startswith('data/checkpoints/') and not (prefix and p.relative_to(base).as_posix().startswith('preview/lm09-full/'))}
    assert set(actual)==set(f),{'missing':list(set(f)-set(actual))[:10],'extra':list(set(actual)-set(f))[:10]}
    for rel,(sha,bytes_) in f.items():
        b=actual[rel].read_bytes();assert len(b)==bytes_ and digest('blob',b)==sha and not actual[rel].is_symlink(),rel
    return {'entries':5482,'treeDirectories':431,'rootTreeSha':TREE,'sourceCommit':HEAD,'publicGitLeaves':len(actual),'assetLeaves':sum(p.startswith('assets/') for p in actual),'publicGitBytes':sum(v[1] for v in f.values())}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--base',type=P);a.add_argument('--site',type=P);x=a.parse_args();f=expected()
    if x.base or x.site:print(json.dumps(verify_base(x.base or x.site,prefix=bool(x.site)),indent=2))
    else:print(json.dumps({'entries':5482,'directories':431,'publicGitLeaves':len(f),'tree':TREE}))
