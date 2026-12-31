"""Full Q226 fourth actual phase replay using bounded streaming strict LSODA.
Input is immutable Q226 stored bank; no remap/optics recalculation and no duplicated row archive.
"""
import os,sys,time,math,json,resource,signal,hashlib,importlib.util,collections
from concurrent.futures import ProcessPoolExecutor,TimeoutError
from pathlib import Path
import numpy as np
import psutil
P=Path(__file__).resolve().parent;Q=P.parent/'Q-226'
def loadmod(name,f):
    sp=importlib.util.spec_from_file_location(name,f);o=importlib.util.module_from_spec(sp);sys.modules[name]=o;sp.loader.exec_module(o);return o
A226=loadmod('q232_archive_base',Q/'archive.py')
B=loadmod('q232_bounded_phase',P/'bounded_phase.py')
M=A226.M;K=A226.K;A=A226.A;R0=A226.R0;CO=A226.CO
WORKERS=3;PENDING=6;SUM_RSS_KIB=1572864;WALL_LIMIT=1800;BANK_WALL=240;POLL=.2
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def hasharrays(*xs):
    h=hashlib.sha256()
    for a in xs:
        a=np.ascontiguousarray(a);h.update(str(a.shape).encode()+b'\0'+a.dtype.str.encode()+b'\0'+a.tobytes())
    return h.hexdigest()
def decode(f,meta):
    a=np.load(f)
    if 'ids'in a:return a['ids'],a['vals']
    bank=a['bank'].astype(np.int32);seed=a['seed'].astype(np.int32);n=a['N0'];t=a['event'];start=meta['start']
    ids=np.column_stack((bank//2,bank%2,seed,np.arange(start,start+len(bank),dtype=np.int32),seed%6))
    return ids,np.column_stack((a['I0'],n,a['I1'],np.where(t>=0.,0.,n),t))
def rows(report):
    """Streaming immutable source: retain at most one bank and one source chunk."""
    bank=None;parts=[];vs=[];start=0
    for meta in report['files']:
        f=Q/meta['file'];assert sha(f)==meta['sha'];a,b=decode(f,meta);assert a.shape==b.shape and len(a)==meta['rows']
        assert np.array_equal(a[:,3],np.arange(start,start+len(a)));start+=len(a);k=a[:,:2]
        bounds=np.r_[0,np.flatnonzero(np.any(k[1:]!=k[:-1],axis=1))+1,len(a)]
        for i,j in zip(bounds[:-1],bounds[1:]):
            t=tuple(map(int,a[i,:2]))
            if bank is not None and t!=bank:
                yield bank,np.concatenate(parts),np.concatenate(vs);parts=[];vs=[]
            bank=t;parts.append(a[i:j]);vs.append(b[i:j])
    if parts:yield bank,np.concatenate(parts),np.concatenate(vs)
    assert start==report['groups']
def phase_groups(ids,vals):
    s,br,k=ids[:,2:].T;i,n=vals[:,:2].T;x=i/n;out=[]
    for kk in range(6):
        js=np.flatnonzero((k==kk)&(s!=895));js=js[np.argsort(x[js])]
        while len(js):
            u=np.searchsorted(x[js],x[js[0]]*1.002,side='right');out.append(js[:u]);js=js[u:]
    out += [np.array([j]) for j in np.flatnonzero(s==895)]
    I=np.array([math.fsum(i[g]) for g in out]);N=np.array([math.fsum(n[g])for g in out])
    return out,I,N
def alarm_handler(signum,frame):raise TimeoutError('Q232 bank wall clock guard')
def worker(key,ids,v,q,p,expected):
    c,l=key
    signal.signal(signal.SIGALRM,alarm_handler);signal.alarm(BANK_WALL)
    try:
        g,I,N=phase_groups(ids,v);assert len(I)==expected['groups'] and len(ids)==expected['packets']
        before=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;cpu=time.process_time();wall=time.monotonic()
        result=B.bank(M,K,q,p,I,N,50.);cpu=time.process_time()-cpu;wall=time.monotonic()-wall
        i,n,oldI,oldN,oldT=v.T
        fi=np.empty_like(i);fn=np.empty_like(n);tm=np.empty_like(n)
        for j,h in enumerate(g):
            if len(h)==1:fi[h]=result['I'][j];fn[h]=result['N'][j]
            else:fi[h]=result['I'][j]*n[h]/N[j];fn[h]=n[h] if result['N'][j]>0 else 0
            tm[h]=result['times'][j]
        deltaI=np.flatnonzero(fi!=oldI);deltaN=np.flatnonzero(fn!=oldN);deltaT=np.flatnonzero(tm!=oldT)
        sign=(tm>=0)==(oldT>=0);err=float(np.max(abs(tm-oldT),initial=0));exact=not len(deltaI) and not len(deltaN) and np.all(sign) and err<3e-5
        if not exact:
            sample=[]
            for j in np.unique(np.r_[deltaI,deltaN,np.flatnonzero(~sign),np.flatnonzero(abs(tm-oldT)>=3e-5)])[:50]:
                sample.append(dict(branch=int(ids[j,3]),seed=int(ids[j,2]),I=float(fi[j]),oldI=float(oldI[j]),N=float(fn[j]),oldN=float(oldN[j]),root=float(tm[j]),oldRoot=float(oldT[j])))
            return dict(status='mismatch',c=c,l=l,mantleDifferences=len(deltaI),numberDifferences=len(deltaN),rootSignDifferences=int(np.count_nonzero(~sign)),maxRootError=err,sample=sample)
        assert np.all((fi>0)==(fn>0)) and np.all((fn==n)|(fn==0.)) and np.all(tm<=50.)
        assert result['nfev']==expected['nfev'],(key,result['nfev'],expected['nfev'])
        assert float(result['Smax'])==expected['Smax']
        strict=result['Smax']<1.
        if strict:assert result['retainedDenseHistories']==0 and result['acceptedSteps']<=B.MAX_STEPS
        else:assert expected['events']==0 and result['nfev']<=239
        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;B.guard()
        # Independent per-bank aggregate from new phase result, source labels unchanged.
        ix=ids[:,2];active=np.bincount(ix,weights=fn,minlength=3840);release=np.bincount(ix,weights=n-fn,minlength=3840);present=np.flatnonzero((active>0)|(release>0))
        actCount=int(np.count_nonzero(fn>0));trace=int(np.count_nonzero((fn>0)&(fn*A[c]<1)))
        report=dict(status='pass',c=c,l=l,packets=len(ids),groups=len(I),strict=bool(strict),positive=actCount,trace=trace,events=int(np.count_nonzero(fn==0.)),rootDifferences=len(deltaT),maxRootErrorSec=err,receiptSHA=hasharrays(ids,fi,fn),sourceReceiptSHA=hasharrays(ids,oldI,oldN),rootSHA=hasharrays(tm),sourceRootSHA=hasharrays(oldT),inputSHA=hasharrays(ids,i,n,q,np.asarray(p)),nfev=result['nfev'],acceptedSteps=result.get('acceptedSteps'),retainedDenseHistories=result.get('retainedDenseHistories'),CPU=cpu,wall=wall,beforeRSSKiB=before,peakRSSKiB=peak)
        assert report['receiptSHA']==report['sourceReceiptSHA']
        roots=np.column_stack((ids[deltaT,3],oldT[deltaT],tm[deltaT])) if len(deltaT) else np.empty((0,3))
        return report,present,active[present]*A[c],release[present]*A[c],roots
    finally:signal.alarm(0)
def stop_workers():
    for ch in psutil.Process(os.getpid()).children(recursive=True):
        try:ch.terminate()
        except psutil.NoSuchProcess:pass
def main():
    report=json.load(open(Q/'results.json'));sourceSHA=sha(Q/'results.json');assert report['status']=='complete' and report['acceptedTime']==24600.
    assert sha(Q/'stage4-bank.npz')==report['bankSHA'];bk=np.load(Q/'stage4-bank.npz');prior=json.load(open(P.parent/'Q-220/fine.json'))[-1];previous=np.load(P.parent/'Q-220'/prior['bank'])
    expected={(x['c'],x['l']):x for x in report['phaseStats']};assert len(expected)==426
    # Stage4 held W/H/P is precisely actual Q226 accepted archive; call new solver only.
    start=time.monotonic();peakSum=0;peakParent=0;peakWorkers=0;samples=0;active=np.zeros(3840);released=np.zeros(3840);rootDiff=[];proof=[];sourceHashes=[];sourceIter=iter(rows(report));queue=collections.deque();logs=P/'bank-results.jsonl'
    p=psutil.Process(os.getpid())
    def monitor():
        nonlocal peakSum,peakParent,peakWorkers,samples
        parent=p.memory_info().rss//1024
        workers=[]
        for ch in p.children(recursive=True):
            try:workers.append(ch.memory_info().rss//1024)
            except psutil.NoSuchProcess:pass
        total=parent+sum(workers);peakSum=max(peakSum,total);peakParent=max(peakParent,parent);peakWorkers=max(peakWorkers,max(workers,default=0));samples+=1
        if total>SUM_RSS_KIB:raise MemoryError('Q232 sampled sum RSS guard, abort stage')
        if time.monotonic()-start>WALL_LIMIT:raise TimeoutError('Q232 complete replay wall guard')
    pool=ProcessPoolExecutor(max_workers=WORKERS)
    try:
        def fill():
            while len(queue)<PENDING:
                try:key,ids,v=next(sourceIter)
                except StopIteration:break
                c,l=key;assert key in expected
                q=bk['q'][c,l];pp=float(bk['p'][c,l]);queue.append((key,pool.submit(worker,key,ids,v,q,pp,expected[key])))
        fill()
        with logs.open('w')as log:
            while queue:
                key,future=queue.popleft()
                while True:
                    monitor()
                    try:res=future.result(timeout=POLL);break
                    except TimeoutError:
                        if future.done():raise
                        continue
                if isinstance(res,dict):
                    (P/'failure.json').write_text(json.dumps(res,indent=2)+'\n');raise RuntimeError('Q232 phase mismatch; no accepted stage')
                row,ix,aa,rr,dd=res;assert (row['c'],row['l'])==key
                active[ix]+=aa;released[ix]+=rr
                if len(dd):rootDiff.append(dd)
                proof.append(row);log.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n');log.flush()
                if len(proof)%25==0:print('accepted bank comparison',len(proof),key,'peak sum RSS KiB',peakSum,'wall',round(time.monotonic()-start,1),flush=True)
                fill()
        monitor()
        pool.shutdown(wait=True)
    except BaseException as e:
        stop_workers();pool.shutdown(wait=False,cancel_futures=True)
        if not (P/'failure.json').exists():(P/'failure.json').write_text(json.dumps(dict(status='rejected',error=str(e),completedBanks=len(proof),wall=time.monotonic()-start,peakSumRSSKiB=peakSum),indent=2)+'\n')
        raise
    assert len(proof)==len(expected) and len({(x['c'],x['l'])for x in proof})==len(expected)
    assert sum(x['packets']for x in proof)==report['groups'] and sum(x['positive']for x in proof)==report['outputPackets'] and sum(x['trace']for x in proof)==report['tracePackets']
    newRel=previous['released']+released;ini=bk['initial'];newGround=bk['ground'];free=bk['free']
    den=np.maximum(ini,1e-250);activeErr=float(np.max(abs(active-bk['active'])/den));relErr=float(np.max(abs(newRel-bk['released'])/den));balance=float(np.max(abs(active+newGround+newRel-ini)/den))
    assert activeErr<3e-12 and relErr<3e-12 and balance<3e-12
    # Per-source aggregate only; unchanged rows are not duplicated.
    np.savez_compressed(P/'origin-replay.npz',active=active,stageReleased=released,cumulativeReleased=newRel,ground=newGround,initial=ini)
    files=[]
    rd=np.concatenate(rootDiff) if rootDiff else np.empty((0,3));assert len(rd)==sum(r['rootDifferences']for r in proof)
    for i in range(0,len(rd),25000):
        f=P/f'root-delta-{len(files):02d}.npz';np.savez_compressed(f,rows=rd[i:i+25000]);assert f.stat().st_size<900000
        files.append(dict(file=f.name,rows=min(25000,len(rd)-i),sha=sha(f)))
    out=dict(status='complete',acceptedTime=24600.,sourceSHA=sourceSHA,sourceBankSHA=report['bankSHA'],sourceArchiveFiles=[dict(file=f['file'],sha=f['sha'],rows=f['rows'])for f in report['files']],banks=len(proof),strictBanks=sum(x['strict']for x in proof),growingFallbackBanks=sum(not x['strict']for x in proof),packets=sum(x['packets']for x in proof),phaseGroups=sum(x['groups']for x in proof),positive=sum(x['positive']for x in proof),trace=sum(x['trace']for x in proof),events=sum(x['events']for x in proof),rootDifferences=len(rd),maxRootErrorSec=max(x['maxRootErrorSec']for x in proof),exactMantleCountAllBanks=True,stageRelease=math.fsum(released),cumulativeRelease=math.fsum(newRel),targetRelease=float(newRel[895]),targetActive=float(active[895]),targetGround=float(newGround[895]),activeOriginRelativeInitialError=activeErr,releasedOriginRelativeInitialError=relErr,originBalanceRelative=balance,workers=WORKERS,pendingBanks=PENDING,observedPeakCombinedRSSKiB=peakSum,observedPeakParentRSSKiB=peakParent,observedPeakIndividualWorkerRSSKiB=peakWorkers,workerHighWaterKiB=max(x['peakRSSKiB']for x in proof),memorySamples=samples,memorySampleIntervalSec=POLL,workerRSSCapKiB=B.WORKER_RSS_KIB,combinedRSSCapKiB=SUM_RSS_KIB,wall=time.monotonic()-start,CPU=math.fsum(x['CPU']for x in proof),wallCapSec=WALL_LIMIT,bankWallCapSec=BANK_WALL,maxAcceptedSteps=max(x['acceptedSteps']or 0 for x in proof),maxNfev=max(x['nfev']for x in proof),stepCap=B.MAX_STEPS,evalCap=B.MAX_RHS,rootDeltaFiles=files,originSHA=sha(P/'origin-replay.npz'),proofSHA=sha(logs),scope='exact archived Q226 phase replay; no new coupled weather')
    (P/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print({k:v for k,v in out.items()if k not in ('sourceArchiveFiles','rootDeltaFiles')},flush=True)
if __name__=='__main__':main()
