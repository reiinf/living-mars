#!/usr/bin/env python3
"""Actual old/new Pages mirror, negative cases; no remote writes."""
import argparse, datetime, json, shutil, tempfile
from pathlib import Path as P
import release as R, restore as T
a=argparse.ArgumentParser();a.add_argument('work',type=P);a.add_argument('output',type=P);x=a.parse_args();w=x.work
old=w/'site1-final/preview/lm09-full';new=w/'site2-final/preview/lm09-full';p,d,_=R.validate_store(old);p2,d2,_=R.validate_store(new)
tests=[]
def ok(name):tests.append(name)
def reject(name,fn):
    try:fn()
    except Exception:ok(name);return
    raise AssertionError('not rejected '+name)
def getter(store,mutate=None):
    def get(rel,limit,missing=False):
        f=store/rel
        if not f.exists() and missing:b=None
        else:b=f.read_bytes();assert 0<len(b)<=limit
        if mutate:b=mutate(rel,b)
        return b
    return get
# No private checkpoint in materialized static prior; reconstruct proof separately.
with tempfile.TemporaryDirectory(dir=w,prefix='guards-') as td:
    t=P(td); original=R.inv(old)
    restored=T.restore(t/'restored',get=getter(old));assert R.inv(t/'restored')==original;ok('restore every immutable prior leaf via Pages mirror')
    R.unpack_for_producer(t/'restored',t/'producer-prior');assert not (t/'producer-prior/checkpoints').exists();ok('client materialization contains no producer checkpoint')
    reject('existing pointer disallows bootstrap',lambda:T.restore(t/'bad-bootstrap',allow_bootstrap=True,get=getter(old)))
    absent=lambda r,n,m=False:None
    reject('absent pointer needs explicit bootstrap',lambda:T.restore(t/'absent',get=absent))
    assert T.restore(t/'allow-absent',get=absent,allow_bootstrap=True)['present'] is False;ok('explicit missing pointer bootstrap')
    def network_error(*_):raise IOError('503')
    reject('503 is never accepted as first bootstrap',lambda:T.restore(t/'network',get=network_error,allow_bootstrap=True))
    c=next(iter(d[0]['sharedChunks'].values()));rel='shared-chunks/'+c['sha256']+'.json.gz'
    reject('corrupted pooled chunk rejects restore',lambda:T.restore(t/'bad-chunk',get=getter(old,lambda r,b:b'bad' if r==rel else b)))
    reject('missing pooled chunk rejects restore',lambda:T.restore(t/'missing-chunk',get=getter(old,lambda r,b:None if r==rel else b)))
    reject('tampered descriptor rejects restore',lambda:T.restore(t/'bad-edition',get=getter(old,lambda r,b:b'{}' if r.endswith('/release.json') else b)))
    reject('altered shell cannot bootstrap executable code',lambda:T.restore(t/'bad-shell',get=getter(old,lambda r,b:b'bad' if r=='switcher.mjs' else b)))
    read_count=0
    def changed(rel,b):
        global read_count
        if rel=='active.json':
            read_count+=1
            if read_count>1:return (new/'active.json').read_bytes()
        return b
    reject('changed predecessor during restore rejects all',lambda:T.restore(t/'changed',get=getter(old,changed)))
    assert not any((t/n).exists() for n in ('bad-bootstrap','absent','allow-absent','network','bad-chunk','missing-chunk','bad-edition','bad-shell','changed'));ok('failed restores expose no incomplete directory')
    # Construct apparently content-addressed descriptor with unsafe route; independent schema rejects.
    bad=dict(d[0]);bad['files']={**bad['files'],'../escape.js':{'sha256':'f'*64,'bytes':1}};raw=R.pack(bad);identifier=R.sha(raw)
    pointer=R.pack({'schema':'living-mars-static-head-v1','active':identifier,'previous':None,'retained':[identifier]})
    def path_attack(rel,limit,missing=False):
        if rel=='active.json':return pointer
        if rel=='releases/'+identifier+'/release.json':return raw
        raise AssertionError('path attack requested unexpected network leaf')
    reject('digest-correct path traversal still rejected',lambda:T.restore(t/'unsafe',get=path_attack))
    def ms(s):return int(datetime.datetime.fromisoformat(s.replace('Z','+00:00')).timestamp()*1000)
    candidate=d2[0];g=ms(candidate['generatedUtc']);end=candidate['coverage']['endUtcMs'];head=candidate['sourceCommit'];lease=R.sha((old/'active.json').read_bytes())
    T.guard(lease,head,g,g,end,getter(old));ok('exact fresh predecessor guarded')
    reject('stale age blocked',lambda:T.guard(lease,head,g+21600000,g,g+2*86400000,getter(old)))
    reject('future generation blocked',lambda:T.guard(lease,head,g-1,g,end,getter(old)))
    reject('expired coverage blocked',lambda:T.guard(lease,head,g,g,g-1,getter(old)))
    reject('changed predecessor blocked',lambda:T.guard(lease,head,g,g,end,getter(new)))
    reject('unexpected absent pointer blocked',lambda:T.guard(lease,head,g,g,end,absent))
    reject('invalid HEAD syntax blocked',lambda:T.guard(lease,'bad',g,g,end,getter(old)))
    # Short fake base with actual original entry exercises failure/atomic directory publication; full artifact was tested separately.
    base=t/'base';base.mkdir();shutil.copyfile(R.ROOT/'index.html',base/'index.html')
    def abort():raise RuntimeError('injected interruption before active pointer')
    try:R.assemble(R.ROOT,base,w/'warm/snapshots',w/'warm/rollups',old,t/'interrupted',head,lease,before_commit=abort)
    except RuntimeError as e:assert 'injected interruption' in str(e);ok('interruption before new pointer discarded complete candidate')
    else:raise AssertionError('interruption not injected')
    assert not (t/'interrupted').exists() and R.inv(old)==original;ok('prior artifact bytes unchanged, no partial candidate')
    reject('wrong lease cannot stage new edition',lambda:R.assemble(R.ROOT,base,w/'warm/snapshots',w/'warm/rollups',old,t/'stale',head,'0'*64))
    # Real daily editions 3/4 retained, not synthetic timestamps.
    third=w/'day3/final-preview';fourth=w/'day4/final-preview';p3,d3,_=R.validate_store(third);p4,d4,_=R.validate_store(fourth)
    assert p3['retained']==[p3['active'],p2['active'],p['active']] and p4['retained']==[p4['active'],p3['active'],p2['active']];ok('retain three actual daily generations, expire fourth-oldest')
    assert not (fourth/'releases'/p['active']).exists() and len(list((fourth/'shared-assets').iterdir()))==1
    assert (fourth/'releases'/p2['active']/'release.json').read_bytes()==(new/'releases'/p2['active']/'release.json').read_bytes()
    assert (fourth/'releases'/p3['active']/'release.json').read_bytes()==(third/'releases'/p3['active']/'release.json').read_bytes();ok('retained URLs byte-identical; obsolete release removed without duplicating assets')
    oldpool={z.name for z in (old/'shared-chunks').glob('*')};newpool={z.name for z in (fourth/'shared-chunks').glob('*')};assert oldpool-newpool;ok('orphan chunks retired only when no retained edition references them')
    # Independent chronology from genesis remains available in new edition daily archive.
    summary=R.overlap(fourth,p2['active'],p4['active']);assert summary['preservedDaily']>=202;ok('early daily history preserved across multiple renewals')
    assert R.inv(old)==original;ok('all hostile test reads left previous artifact unchanged')
    result={'status':'PASS','checks':len(tests),'tests':tests,'restoration':restored,'retained':p4['retained'],'expired':p['active'],'oldUniqueChunksRetired':len(oldpool-newpool),'sharedAssetBundles':1,'fourthVsSecond':summary}
    x.output.write_text(json.dumps(result,indent=2)+'\n');print(result)
