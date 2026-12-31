#!/usr/bin/env python3
"""No network or deploy. Replay publication failure/lease guards locally."""
import argparse, importlib.util, json, pathlib, shutil, tempfile
p=argparse.ArgumentParser();p.add_argument('warm',type=pathlib.Path);p.add_argument('warm_rollups',type=pathlib.Path);p.add_argument('out',type=pathlib.Path);a=p.parse_args()
here=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q205_build',here/'build.py');b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
root=b.ROOT;old=root/'docs/research/Q-196/chrome-fixture';oldr=root/'docs/research/Q-204/fixture';head=b.read(here/'source-pin.json')['head']
checks=[]
def ok(name,test):
    assert test,name;checks.append(name)
def reject(name,fn,part):
    try:fn()
    except Exception as e:ok(name,part in str(e))
    else:raise AssertionError('unexpected success: '+name)
with tempfile.TemporaryDirectory(prefix='q205-guard-') as tmp:
    t=pathlib.Path(tmp);s=t/'site';pointer=s/'active.json'
    fn=lambda fixture,boot,expect,rr=oldr,h=head,**kw:b.bind(root,fixture,s,boot,expect,h,rr,**kw)
    reject('empty store requires explicit bootstrap',lambda:fn(old,False,None),'explicit bootstrap')
    reject('wrong canonical Git source pin',lambda:fn(old,True,None,h='a'*40),'unverified source')
    initial=fn(old,True,None);oldptr=pointer.read_bytes();old_inventory=b.files(s/'releases'/initial['edition'])
    ok('bootstrap immutable release verified',b.sha(oldptr)==initial['pointerSha256'])
    reject('bootstrap cannot overwrite initialized store',lambda:fn(old,True,None),'bootstrap only')
    reject('stale predecessor lease',lambda:fn(a.warm,False,'f'*64,a.warm_rollups),'stale predecessor')
    reject('generation may not go backwards or replay old',lambda:fn(old,False,b.sha(oldptr)),'generation not newer')
    reject('previous rollups cannot silently disappear',lambda:fn(a.warm,False,b.sha(oldptr),None),'do not remove')
    reject('rollups bound to previous manifest cannot accompany new snapshots',lambda:fn(a.warm,False,b.sha(oldptr),oldr),'optional sidecar')
    corrupt=t/'bad-fixture';shutil.copytree(a.warm,corrupt)
    first=b.read(corrupt/'manifest.json')['tiers'][0]['chunks'][0];f=corrupt/first['href'];f.write_bytes(f.read_bytes()+b'x')
    reject('corrupted immutable chunk rejected',lambda:fn(corrupt,False,b.sha(oldptr),a.warm_rollups),'chunk digest')
    def interrupted():raise RuntimeError('interrupted before pointer')
    reject('interrupted candidate not exposed',lambda:fn(a.warm,False,b.sha(oldptr),a.warm_rollups,before_commit=interrupted),'interrupted before pointer')
    ok('old active pointer byte identical after faults',pointer.read_bytes()==oldptr)
    ok('old retained edition byte identical',b.files(s/'releases'/initial['edition'])==old_inventory)
    orphan=[x.name for x in (s/'releases').iterdir() if x.name!=initial['edition']];ok('one intact orphan ready for resume',len(orphan)==1)
    final=fn(a.warm,False,b.sha(oldptr),a.warm_rollups)
    ok('resume exact orphan without rewriting',final['edition']==orphan[0])
    ok('pointer flips only after all guards',b.read(pointer)['active']==final['edition'] and b.sha(pointer.read_bytes())==final['pointerSha256'])
    ok('old edition retained after successful switch',b.files(s/'releases'/initial['edition'])==old_inventory)
    ok('client seed checkpoint payloads absent',not list((s/'releases').glob('*/data/snapshots/checkpoints')))
    proof={'status':'PASS','checks':len(checks),'tests':checks,'cold':initial,'warm':final}
    a.out.write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps(proof,indent=2))
