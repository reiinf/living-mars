"""Independent validation of compressed donor codec, actual raw remap,
eligible source-tag reconstruction, active/free endpoint and fail-closed codec."""
import json,math,time,resource,hashlib,collections,struct,zlib
from pathlib import Path
import numpy as np
import run as X
E=X.E;P=X.P;Q=X.Q;S=X.S;A=X.A;C=X.C
count=0;worst=collections.defaultdict(float)
def ck(ok,n=1):
    global count
    assert bool(ok);count+=n
def close(a,b,tag,tol=4e-11):
    a=np.asarray(a);b=np.asarray(b);z=float(np.max(abs(a-b)/np.maximum(np.maximum(abs(a),abs(b)),1e-250),initial=0));worst[tag]=max(worst[tag],z);ck(z<=tol,a.size)
def source_hist(s,fields):
    d=collections.defaultdict(list)
    for k,row in zip(s,fields):d[int(k)].append(row)
    result=np.zeros((3840,fields.shape[1]))
    for k,rr in d.items():result[k]=[math.fsum(y[j]for y in rr)for j in range(fields.shape[1])]
    return result
def independent_tags(raw,groups,blob,I,N,stage):
    dl,dp,s,b,i,n=C.decode(blob);ck(np.array_equal(np.sort(dp),np.arange(len(raw))),len(raw))
    rr=np.column_stack((s,b,s%6,i,n));restore=np.empty_like(raw);restore[dp]=rr;ck(np.array_equal(restore,raw),raw.size)
    tags=0;srcI=collections.defaultdict(list);srcN=collections.defaultdict(list);j=0;maxspan=0.
    for z,sz in enumerate(dl):
        h=dp[j:j+int(sz)];a=rr[j:j+int(sz)];ck(np.array_equal(h,groups[z]),len(h));ck(math.fsum(a[:,3])==I[z] and math.fsum(a[:,4])==N[z])
        ck(len(set(a[:,2]))==1 and np.all(a[:,3:]>0))
        if np.any(a[:,0]==895):ck(len(a)==1)
        by=collections.defaultdict(list)
        for t in a:by[int(t[0])].append(t)
        for sd,gg in by.items():
            ii=math.fsum(t[3]for t in gg);nn=math.fsum(t[4]for t in gg);ck(ii>0 and nn>0);srcI[sd].append(ii);srcN[sd].append(nn);tags+=1
        maxspan=max(maxspan,float(max(a[:,3]/a[:,4])/min(a[:,3]/a[:,4])-1));j+=int(sz)
    ck(j==len(raw) and tags==stage['tagRecords'] and maxspan<=.0100000001)
    hh=source_hist(raw[:,0].astype(int),raw[:,3:5])
    for sd in srcI:close(math.fsum(srcI[sd]),hh[sd,0],'groupSourceI');close(math.fsum(srcN[sd]),hh[sd,1],'groupSourceN')
    return tags
def main():
    start=time.monotonic();base=json.load(open(P/'baseline.json'));compressed=json.load(open(P/'compressed.json'));endpoint=json.load(open(P/'endpoint.json'));pre=json.load(open(P/'preflight.json'))
    ck(pre['status'].startswith('NO-GO') and all(not z['present'] for z in pre['cache'].values()))
    ck(pre['actualPriorForcingExact'] and [r[1] for r in pre['nextActualOrbitalMidpointForcing']]==[24625.,24675.,24725.,24775.])
    ck(X.sha(P/'baseline.jsonl')==base['receiptSHA']and X.sha(P/'compressed.jsonl')==compressed['receiptSHA']and X.sha(P/'endpoint.jsonl')==endpoint['receiptSHA'])
    b0={(r['c'],r['l']):r for r in map(json.loads,(P/'baseline.jsonl').read_text().splitlines())};b1={(r['c'],r['l']):r for r in map(json.loads,(P/'compressed.jsonl').read_text().splitlines())};ep={(r['c'],r['l']):r for r in map(json.loads,(P/'endpoint.jsonl').read_text().splitlines())}
    ck(len(b0)==len(b1)==len(ep)==426)
    report=json.load(open(Q/'results.json'));x=E.A226.load(4);r3,a3=E.V.old(3);prior=E.V.prior(a3);bk=np.load(Q/'stage4-bank.npz');old=np.load(S/r3['bank'])
    packets,storage=X.load_compressed();ck(storage['paths']==159916 and storage['codecBytes']==compressed['storage']['codecBytes'])
    store=X.Donors(packets);rawPaths=eligiblePaths=tags=groups=positive=trace=0;sourceI=np.zeros(3840);sourceN=np.zeros(3840);archI=np.zeros(3840);archN=np.zeros(3840);active=np.zeros(3840)
    activeI=np.zeros((320,2,6));activeN=activeI.copy();last_blob=None
    for (c,l),ids,v in E.R.rows(report):
        # Original donor loop vs vectorized compressed decoder, exact actual raw path.
        raw=E.PA.raw_inputs(c,l,x,prior);a=X.compressed_raw(c,l,x,store);ck(np.array_equal(raw,a),raw.size)
        ck(X.digest(raw)==b0[c,l]['sha']==b1[c,l]['sha']);rawPaths+=len(raw)
        h=source_hist(raw[:,0].astype(int),raw[:,3:5]);h0=source_hist(ids[:,2],v[:,:2]);close(h,h0,'actualSourceRemap')
        sourceI+=h[:,0]*A[c];sourceN+=h[:,1]*A[c];archI+=h0[:,0]*A[c];archN+=h0[:,1]*A[c]
        if b1[c,l]['decision']=='eligible':
            E.ERR=E.TOL=.01;g,I,N,st,row=E.plan(raw,bk['q'][c,l],float(bk['p'][c,l]))
            ck(row['planSHA']==b1[c,l]['planSHA']==X.Q250[c,l]['planSHA'] and np.all(st>=0))
            perm=np.concatenate(g).astype('<u4');lens=np.array([len(z)for z in g],'<u4');members=raw[perm]
            cols=(members[:,0].astype('<u2'),members[:,1].astype('<u4'),members[:,3].astype('<f8'),members[:,4].astype('<f8'))
            blob=C.encode((lens,perm,*cols));ck(hashlib.sha256(blob).hexdigest()==b1[c,l]['groupSHA']);tags+=independent_tags(raw,g,blob,I,N,b1[c,l]);groups+=len(g);eligiblePaths+=len(raw);last_blob=blob
        # Endpoint output all actual positive paths, including tiny sub-one.
        mask=v[:,3]>0;ii=ids[mask];vv=v[mask];out=np.column_stack((ii[:,2:5],vv[:,2:4]));cols=(out[:,0].astype('<u2'),out[:,1].astype('<u4'),out[:,3].astype('<f8'),out[:,4].astype('<f8'))
        blob=C.encode(cols);sd,br,im,nm=C.decode(blob);rec=np.column_stack((sd,br,sd%6,im,nm));ck(np.array_equal(out,rec),out.size)
        ck(X.digest(out)==ep[c,l]['rawSHA'] and hashlib.sha256(blob).hexdigest()==ep[c,l]['codecSHA'])
        positive+=len(out);trace+=int(np.sum(nm*A[c]<1))
        for seed,i0,n0 in zip(sd,im,nm):active[int(seed)]+=n0*A[c];activeI[c,l,int(seed)%6]+=i0;activeN[c,l,int(seed)%6]+=n0
    ck(rawPaths==760436 and eligiblePaths==300737 and groups==47804 and tags==103246)
    ck(positive==493438 and trace==452199);ck(np.array_equal(activeI,bk['phaseI'])and np.array_equal(activeN,bk['phaseN']),activeI.size+activeN.size)
    close(sourceI,archI,'globalRawOpeningI');close(sourceN,archN,'globalRawOpeningN');close(active,bk['active'],'activeSourceN')
    # Independent actual ground ledger from prior paths and previous accepted state.
    gi,gn,fi,go=E.V.actual_ground(x,prior);close(gi,bk['groundI'],'actualGroundI');close(gn,bk['groundN'],'actualGroundN');close(old['ground']+go,bk['ground'],'cumulativeGroundSource')
    free=np.zeros(3840);freeRows=0
    for m in report['freeFiles']:
        a=np.load(Q/m['file'])['rows'];cc,ll,sd,kk,n=a.T;cols=((cc*2+ll).astype('<u2'),sd.astype('<u2'),n.astype('<f8'))
        blob=C.encode(cols);bb,s,n1=C.decode(blob);r=np.column_stack((bb//2,bb%2,s,s%6,n1));ck(np.array_equal(r,a),a.size);freeRows+=len(a)
        for c,seed,n0 in zip(bb//2,s,n1):free[int(seed)]+=n0*A[c]
    close(free,bk['free'],'freeSourceN');close(active+bk['ground']+free,bk['initial'],'sourceLedgerN')
    # Corrupted/truncated/trailing and exaggerated decoded length fail closed; positive inputs unchanged.
    assert last_blob is not None;guards=0
    bad=bytearray(last_blob);bad[-1]^=1
    cap=bytearray(last_blob);struct.pack_into('<I',cap,C.HEAD.size+2,C.MAX_ROWS+1)
    for z in (bytes(bad),last_blob[:-1],last_blob+b'\0',bytes(cap),b'bad'):
        try:C.decode(z)
        except (ValueError,zlib.error):guards+=1
        else:raise AssertionError('malformed codec accepted')
    ck(guards==5);ck(np.array_equal(C.decode(last_blob)[1],C.decode(last_blob)[1]))
    out=dict(status='PASS',checks=count,maxErrors=dict(worst),rawPaths=rawPaths,eligiblePaths=eligiblePaths,eligibleGroups=groups,sourceTags=tags,positive=positive,subOne=trace,freeRows=freeRows,priorStorageExact=True,actualRemapBitwise=True,endpointMantleBitwise=True,endpointNumberBitwise=True,codecGuardRejections=guards,wall=time.monotonic()-start,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    X.jsonwrite('verification.json',out);print(out,flush=True)
if __name__=='__main__':main()
