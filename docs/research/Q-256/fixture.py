"""Small real portable fixtures and fair global-chunk NPZ reference.
No full duplicate endpoint archive."""
import json,math,time,io,hashlib
import numpy as np
from pathlib import Path
import run as X
E=X.E;P=X.P;C=X.C
def main():
    report=json.load(open(X.Q/'results.json'));x=E.A226.load(4);_,a=E.V.old(3);prior=E.V.prior(a);bk=np.load(X.Q/'stage4-bank.npz')
    eligible=min((r for r in X.Q250.values()if r['reason']=='eligible'),key=lambda r:r['raw']);key=eligible['c'],eligible['l'];raw=E.PA.raw_inputs(*key,x,prior)
    E.ERR=E.TOL=.01;g,I,N,st,row=E.plan(raw,bk['q'][key],float(bk['p'][key]));assert row['planSHA']==eligible['planSHA']
    perm=np.concatenate(g).astype('<u4');lens=np.array([len(z)for z in g],'<u4');cols=X.pkt(raw[perm]);blob=C.encode((lens,perm,*cols))
    f=P/'fixture-eligible.q256';f.write_bytes(blob);assert len(blob)<20000
    dl,dp,s,b,i,n=C.decode(f.read_bytes());rr=np.column_stack((s,b,s%6,i,n));rec=np.empty_like(raw);rec[dp]=rr;assert np.array_equal(rec,raw)
    # Equal checkpoint fields, but chunked NPZ with explicit bank ID rather than
    # per-bank retrieval. Both conventions store exact active branch/seed/I/N.
    chunk=[];size=0;rows=0;t=time.process_time();chunkRows=0
    def flush(a):
        if not len(a):return 0
        return X.npzsize(bank=a[:,0].astype('<u2'),seed=a[:,1].astype('<u2'),branch=a[:,2].astype('<u4'),I=a[:,3],N=a[:,4])
    for (c,l),ids,v in E.R.rows(report):
        m=v[:,3]>0;ii=ids[m];vv=v[m];a=np.column_stack((np.full(len(ii),c*2+l),ii[:,2],ii[:,3],vv[:,2],vv[:,3]))
        chunk.append(a);chunkRows+=len(a);rows+=len(a)
        if chunkRows>=32000:
            z=np.concatenate(chunk);size+=flush(z[:32000]);chunk=[z[32000:]];chunkRows=len(chunk[0])
    if chunkRows:size+=flush(np.concatenate(chunk))
    assert rows==493438
    out=dict(status='PASS',fixtureBank=list(key),rawPaths=len(raw),groups=len(g),tags=row['tagRecords'],fixtureFile=f.name,fixtureBytes=f.stat().st_size,fixtureSHA=X.sha(f),rawSHA=X.digest(raw),planSHA=row['planSHA'],globalChunkNPZSameCheckpointFieldsBytes=size,globalChunkRows=32000,globalChunkExplicitBankField=True,globalChunkNPZCPU=time.process_time()-t)
    X.jsonwrite('fixture.json',out);print(out,flush=True)
if __name__=='__main__':main()
