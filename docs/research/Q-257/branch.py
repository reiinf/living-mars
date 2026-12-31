"""Bounded independent uncached replay of actual conditional branch steps.
Archive audits already validate every stored thermo transaction; additionally
replay all distinct current event steps up to a declared cap, or select
first/last of each class and evenly spaced steps. No changed model parameters.
"""
from pathlib import Path
import sys,json,numpy as np,collections
from audit import P,q,ext,SCALARS,v,iv,eq
from retention import sha

def run():
    p=P/'continue-index.json';j=json.loads(p.read_text());priorPath=P.parent/'Q-251/continue-index.json';prior=json.loads(priorPath.read_text());old={k:sum(len(c[k])for c in prior['chunks'])for k in ('repaired','phasefix','extensions')};cur={k:sum(len(c[k])for c in j['chunks'])for k in old};by={};eventRows=[];checks=0
    for c in j['chunks']:
        f=c.get('entryPrefix','');assert sha(P/c['file'])==c['sha'];checks+=1
        with np.load(P/c['file'],allow_pickle=False) as a:
            for k,raw,shape in [('repaired','repaired',(2,11)),('phasefix','phasefix',(3,13)),('extensions','extensions',(3,11))]:
                arr=a[f+raw];meta=c[k];assert arr.shape==(len(meta),*shape);assert np.all(np.isfinite(arr));checks+=2
                for idx,(z,m) in enumerate(zip(arr,meta)):
                    assert 0<=m['step']<c['steps'];checks+=1
                    # Re-read physical stocks independently from packed archive.
                    A=z[0,:8].reshape(2,4);B=z[-1,:8].reshape(2,4)
                    assert np.all(A[:,:3]>=0) and np.all(B[:,:3]>=0);checks+=12
                    if k=='repaired':
                        assert np.array_equal(A[:,:3],B[:,:3]);assert np.array_equal(z[0,8:],z[-1,8:]);checks+=8
                    else:
                        E=z[1,:8].reshape(2,4);layer=0 if k=='phasefix' else int(m['layer']);f0=A[layer,2];assert f0>0 and E[layer,2]==0 and B[layer,2]==0 and f0==m['convertedKg'];checks+=4
                        assert np.array_equal(z[0,9:],z[-1,9:]);checks+=1
                    key=(c['sol'],int(m['step']));by.setdefault(key,[]).append((k,idx));eventRows.append(dict(sol=c['sol'],localStep=int(m['step']),kind=k,phaseCall=m.get('phaseCall'),band=m.get('band'),layer=m.get('layer'),convertedKgM2=m.get('convertedKg'),heatJm2=m.get('heatJm2',m.get('heat')),stage=m.get('stage')))
    keys=sorted(by);cap=48
    if len(keys)<=cap:selected=keys
    else:
        required=set()
        for k in cur:
            kkeys=[x for x in keys if any(y[0]==k for y in by[x])]
            if kkeys:required.update((kkeys[0],kkeys[-1]))
        selected=set(required)
        for idx in np.linspace(0,len(keys)-1,cap,dtype=int):
            if len(selected)>=cap:break
            selected.add(keys[int(idx)])
        selected=sorted(selected)
    proof=[]
    for sol,i in selected:
        c=j['chunks'][sol-1];f=c.get('entryPrefix','')
        with np.load(P/c['file'],allow_pickle=False)as a:opening=a[f+'states'][i].copy();closing=a[f+'states'][i+1].copy();record=a[f+'records'][i].copy();saved=a[f+'stats'][i].copy()
        A,U,M=q.unpack(opening);B,V,Z,s,stage,events,calls,fix,phase,extra=ext.step(A,U,M,float(record[1]),q.SOL[int(record[2])],strict=True,conditional=True,extend=True)
        assert np.array_equal(q.pack(B,V,Z),closing) and np.array_equal(np.array([s[k]for k in SCALARS]+s['contacts']),saved);checks+=2
        actual={'repaired':len(fix),'phasefix':len(phase),'extensions':len(extra)};expected={k:sum(x[0]==k for x in by[(sol,i)])for k in cur};assert actual==expected;checks+=3
        proof.append(dict(sol=sol,localStep=i,globalStartingStep=int(record[4]),activeLs=float(q.END[int(record[2])]),h=float(record[1]),identicalEndpoint=True,identicalScalarLedger=True,eventCounts=actual))
    out=dict(scope='all current conditional transaction raw stock shapes and explicit conversion checks; bounded uncached full replay of actual event steps with exact endpoint and scalar equality; prior counts SHA-pinned, rates not known, no branch invocation implies no event on recorded steps only',checks=checks,previousSourceSha=sha(priorPath),previousCounts=old,currentCounts=cur,distinctEventSteps=len(keys),selectedReplaySteps=len(selected),replayCap=cap,fullEventStepReplay=len(keys)==len(selected),events=eventRows,replay=proof)
    (P/'branch-verification.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('branch reactivation',checks,old,cur,len(keys),len(selected))
if __name__=='__main__':run()
