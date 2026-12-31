#!/usr/bin/env python3
"""Read-only restore of public immutable Q210 preview. No credentials, writes only new scratch."""
import argparse, concurrent.futures, hashlib, json, os, re, tempfile, urllib.error, urllib.request
from urllib.parse import quote
from pathlib import Path as P
import release as R
PUBLIC='https://reiinf.github.io/living-mars/preview/lm09-full/'
class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self,*_args,**_kwargs):return None
def public_get(rel,limit,missing=False):
    R.req(R.safe_rel(rel) and type(limit)==int and 0<limit<=35_000_000,'read path or size')
    url=PUBLIC+quote(rel,safe='/')
    request=urllib.request.Request(url,headers={'Accept-Encoding':'identity','Cache-Control':'no-cache','User-Agent':'LivingMars-Q210-release-check'})
    try:
        # No proxy-supplied cookies, no redirect, no implicit auth. System proxy is allowed.
        with urllib.request.build_opener(NoRedirect()).open(request,timeout=20) as res:
            R.req(res.status==200 and res.geturl()==url,'HTTP response')
            n=res.headers.get('Content-Length')
            if n is not None:R.req(n.isdigit() and int(n)<=limit,'HTTP declared budget')
            b=res.read(limit+1);R.req(0<len(b)<=limit,'HTTP actual budget')
            return b
    except urllib.error.HTTPError as e:
        if missing and e.code in (404,410):return None
        raise
def restore(out,root=R.ROOT,allow_bootstrap=False,get=public_get):
    R.req(not out.exists() and root not in out.resolve().parents and out.resolve()!=root,'fresh external restore')
    b=get('active.json',4096,True)
    if b is None:
        R.req(allow_bootstrap,'missing pointer; explicit first preview bootstrap required')
        return {'present':False,'pointerSha256':None,'downloadBytes':0,'objects':0}
    R.req(not allow_bootstrap,'bootstrap forbidden on existing preview')
    with tempfile.TemporaryDirectory(dir=out.parent,prefix='.restore-') as td:
        s=P(td)/'preview';s.mkdir();(s/'active.json').write_bytes(b);p=R.pointer(s);count=1;bytesum=len(b);budget={}
        for i in p['retained']:
            db=get('releases/'+i+'/release.json',768*1024);R.req(R.sha(db)==i,'remote descriptor digest');R.put(s/'releases'/i/'release.json',db);count+=1;bytesum+=len(db)
            d=R.read_edition(s,i)
            def declare(rel,v,local=None):
                R.req(rel not in budget or budget[rel][0]==v,'descriptor conflict')
                budget[rel]=(v,local)
            for rel,v in d['files'].items():declare('releases/'+i+'/'+rel,v)
            for rel,v in d['sharedAssets']['files'].items():declare('shared-assets/'+d['sharedAssets']['bundle']+'/'+rel,v,root/'assets'/rel)
            for rel,v in d['sharedChunks'].items():declare('shared-chunks/'+v['sha256']+'.json.gz',v)
        R.req(len(budget)<=R.MAX_PREVIEW_FILES and sum(v['bytes'] for v,_ in budget.values())<=R.MAX_PREVIEW,'remote total budget')
        # Shell is trusted source, not a mutable remote program. If old shell differs, stop for migration review.
        switch=(R.H.parent/'Q-205/switcher.mjs').read_text().replace("must(d.schema==='living-mars-static-edition-v1'","must(d.poolSchema==='q210-shared-v1'&&d.schema==='living-mars-static-edition-v1'").encode()
        shell={'index.html':(R.H.parent/'Q-205/index.html').read_bytes(),'switcher.mjs':switch,'policy.json':None}
        for rel,want in shell.items():
            raw=get(rel,768*1024);R.req(want is None or raw==want,'remote shell differs from reviewed source');R.put(s/rel,raw);count+=1;bytesum+=len(raw)
        def one(kv):
            rel,(v,local)=kv
            use_local=False
            if local and local.is_file() and not local.is_symlink() and local.stat().st_size==v['bytes']:
                raw=local.read_bytes();use_local=R.sha(raw)==v['sha256']
            if not use_local:raw=get(rel,v['bytes'])
            R.req(len(raw)==v['bytes'] and R.sha(raw)==v['sha256'],'remote payload digest '+rel)
            R.put(s/rel,raw);return (0 if use_local else len(raw),not use_local)
        with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
            for n,dl in pool.map(one,budget.items()):count+=int(dl);bytesum+=n
        R.validate_store(s)
        # Re-read predecessor to detect a change during restore.
        R.req(get('active.json',4096,False)==b,'pointer changed while restoring')
        os.rename(s,out)
        return {'present':True,'pointerSha256':R.sha(b),'downloadBytes':bytesum+len(b),'objects':count+1,'retained':p['retained']}
def guard(expected,candidate_head,now_ms,generated,coverage_end,get=public_get):
    R.req(re.fullmatch(r'[a-f0-9]{40}',candidate_head),'candidate head')
    R.req(0<=now_ms-generated<6*3600000 and coverage_end>=now_ms and coverage_end<=generated+2*86400000,'candidate stale/coverage')
    b=get('active.json',4096,True)
    R.req((R.sha(b) if b else None)==expected,'changed/missing predecessor')
    return {'status':'guard-passed-not-deployed','expected':expected}
if __name__=='__main__':
    a=argparse.ArgumentParser();sub=a.add_subparsers(dest='cmd',required=True)
    s=sub.add_parser('restore');s.add_argument('out',type=P);s.add_argument('--bootstrap',action='store_true')
    g=sub.add_parser('guard');g.add_argument('expected');g.add_argument('candidate_head');g.add_argument('generated',type=int);g.add_argument('coverage_end',type=int)
    x=a.parse_args()
    if x.cmd=='restore':
        q=restore(x.out,allow_bootstrap=x.bootstrap);print(json.dumps(q))
    else:
        import time
        print(json.dumps(guard(None if x.expected=='absent' else x.expected,x.candidate_head,int(time.time()*1000),x.generated,x.coverage_end)))
