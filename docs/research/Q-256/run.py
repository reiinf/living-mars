"""No optical cache download. Real Q220 stage3→stage4 remap via bounded
lossless compressed donor state; exact Q226/Q232 endpoint serialization.
"""
import json,sys,math,time,resource,hashlib,io,functools,collections,subprocess
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;Q=D/'Q-226';S=D/'Q-220'
sys.path.insert(0,str(D/'Q-238'))
import experiment as E
# Explicit local codec import; no external data, no Q192 provider import.
import importlib.util
def loadmod(name,f):
    sp=importlib.util.spec_from_file_location(name,f);o=importlib.util.module_from_spec(sp);sys.modules[name]=o;sp.loader.exec_module(o);return o
C=loadmod("q256_codec",P/'codec.py')
A=E.A;Q250={ (r['c'],r['l']):r for r in map(json.loads,(D/'Q-250/eligibility.jsonl').read_text().splitlines())}
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def digest(a):return E.R.hasharrays(a)
def jsonwrite(f,data):(P/f).write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
def rowswrite(f,data):(P/f).write_text(''.join(json.dumps(z,separators=(',',':'),allow_nan=False)+'\n'for z in data))
def npzsize(**kw):
    b=io.BytesIO();np.savez_compressed(b,**kw);return len(b.getvalue())
def pkt(a):
    # a columns s,b,k,i,n, k derived from s%6. Reject narrowing errors.
    assert np.all(a[:,0]==a[:,0].astype(np.uint16))and np.all(a[:,1]==a[:,1].astype(np.uint32))
    assert np.all(a[:,2]==a[:,0].astype(np.uint16)%6)and np.all(a[:,3:]>0)
    return (a[:,0].astype('<u2'),a[:,1].astype('<u4'),a[:,3].astype('<f8'),a[:,4].astype('<f8'))
def unpkt(blob):
    s,b,i,n=C.decode(blob);assert s.dtype==np.dtype('<u2')and b.dtype==np.dtype('<u4')and i.dtype==n.dtype==np.dtype('<f8')and len(s)==len(b)==len(i)==len(n)
    assert np.all(i>0)and np.all(n>0)
    return np.column_stack((s,b,s%6,i,n))
def stage3_rows():
    r=json.load(open(S/'fine.json'))[2];key=None;buf=[]
    for fn in r['files']:
        a=np.load(S/fn)['rows'];assert a.shape[1]==10
        a=a[a[:,8]>0]
        if len(a)==0:continue
        keys=a[:,:2];cuts=np.r_[0,np.flatnonzero(np.any(keys[1:]!=keys[:-1],axis=1))+1,len(a)]
        for p,q in zip(cuts[:-1],cuts[1:]):
            k=tuple(map(int,keys[p]))
            if key is not None and k!=key:yield key,np.concatenate(buf);buf=[]
            key=k;buf.append(a[p:q][:,[2,3,4,7,8]])
    if buf:yield key,np.concatenate(buf)
def load_compressed():
    packets={};stats=collections.Counter();t=time.process_time()
    for key,a in stage3_rows():
        cols=pkt(a);blob=C.encode(cols);b=unpkt(blob);assert np.array_equal(a,b)
        packets[key]=blob;stats.update(paths=len(a),codecBytes=len(blob),rawMinimalBytes=sum(x.nbytes for x in cols),npzSameFieldsBytes=npzsize(seed=cols[0],branch=cols[1],I=cols[2],N=cols[3]),oldFloatBytes=a.nbytes)
    stats['encodeAuditCPU']=time.process_time()-t
    assert stats['paths']==159916
    return packets,dict(stats)
class Donors:
    def __init__(self,packets):self.packets=packets;self.hits=0;self.misses=0;self.maxDecodedBytes=0;self.cacheBytes=0;self.cache=collections.OrderedDict()
    def get(self,key):
        if key not in self.packets:return np.empty((0,5))
        if key in self.cache:self.hits+=1;self.cache.move_to_end(key);return self.cache[key]
        self.misses+=1;a=unpkt(self.packets[key]);self.cache[key]=a;self.cacheBytes+=a.nbytes
        if len(self.cache)>12:
            _,old=self.cache.popitem(last=False);self.cacheBytes-=old.nbytes
        self.maxDecodedBytes=max(self.maxDecodedBytes,self.cacheBytes);return a
def compressed_raw(c,l,x,store):
    out=[]
    # Same actual donor order, independent vectorized expansion of compressed state.
    # Fractions formula matches Q226 independent raw oracle operation order exactly.
    for d,w in E.V.donors(x,l,c).items():
        a,b=x['mixMass'][d]/x['q0'][d,:,0];ff=x['fallFrac'][d];gf=x['groundFrac'][d]
        v=(a*(1-ff),(1-b)*(1-ff))if l==1 else ((1-a+a*ff)*(1-gf),(b+(1-b)*ff)*(1-gf))
        for ll in (0,1):
            p=store.get((d,ll))
            if len(p)==0:continue
            f=w*v[ll][p[:,2].astype(int)];mask=f>0
            if np.any(mask):
                b=p[mask].copy();b[:,3:]*=f[mask,None];assert np.all(b[:,3:]>0);out.append(b)
    a=np.concatenate(out)if out else np.empty((0,5))
    assert len(a)>0 and len(a)<=30000
    return a
def baseline():
    start=time.monotonic();cpu=time.process_time();x=E.A226.load(4);r=json.load(open(Q/'results.json'));_,a3=E.V.old(3);prior=E.V.prior(a3)
    buildCPU=time.process_time()-cpu;t=time.process_time();receipts=[];rawCount=0
    for (c,l),ids,v in E.R.rows(r):
        raw=E.PA.raw_inputs(c,l,x,prior);rawCount+=len(raw);receipts.append(dict(c=c,l=l,raw=len(raw),sha=digest(raw),initialI=float(math.fsum(raw[:,3])),initialN=float(math.fsum(raw[:,4]))))
    remapCPU=time.process_time()-t;assert len(receipts)==426 and rawCount==760436
    rowswrite('baseline.jsonl',receipts);jsonwrite('baseline.json',dict(rawPaths=rawCount,banks=len(receipts),priorBuildCPU=buildCPU,remapAndReceiptCPU=remapCPU,totalCPU=time.process_time()-cpu,wall=time.monotonic()-start,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,sourceArrayBytes=a3.nbytes,priorPaths=sum(len(x)for x in prior.values()),receiptSHA=sha(P/'baseline.jsonl')))
def compress_group(raw,g,I,N,row):
    # Member stream sorted by phase group; index restores exact original order.
    perm=np.concatenate(g).astype('<u4');lens=np.array([len(z)for z in g],'<u4');assert np.array_equal(np.sort(perm),np.arange(len(raw)))
    cols=pkt(raw[perm]);blob=C.encode((lens,perm,*cols));dl,dp,s,b,i,n=C.decode(blob)
    assert np.array_equal(dl,lens)and np.array_equal(dp,perm)
    rr=np.column_stack((s,b,s%6,i,n));restore=np.empty_like(raw);restore[dp]=rr;assert np.array_equal(restore,raw)
    # Reconstruct dynamic variables and sparse origin tag ledger exactly from
    # lossless member data. No separate permanent tag-state duplication.
    src=hashlib.sha256();offset=0;tags=0
    for j,k in enumerate(dl):
        h=dp[offset:offset+int(k)];t=rr[offset:offset+int(k)]
        ii=math.fsum(t[:,3]);nn=math.fsum(t[:,4]);assert ii==I[j]and nn==N[j]
        seed=t[:,0].astype(int);tag=[]
        for sd in np.unique(seed):
            a=t[seed==sd];tag.append((int(sd),math.fsum(a[:,3]),math.fsum(a[:,4])))
        tags+=len(tag);src.update(np.asarray([int(k),len(tag)],'<i4').tobytes()+np.asarray(h,'<i4').tobytes()+np.asarray(tag,'<f8').tobytes());offset+=int(k)
    assert offset==len(raw)and src.hexdigest()==row['planSHA']and tags==row['tagRecords']
    return dict(groupCodecBytes=len(blob),groupNPZSameFieldsBytes=npzsize(lens=lens,perm=perm,seed=cols[0],branch=cols[1],I=cols[2],N=cols[3]),groupMemberMinimalBytes=sum(x.nbytes for x in cols)+lens.nbytes+perm.nbytes,groupSHA=hashlib.sha256(blob).hexdigest(),tagRecords=tags,groups=len(g))
def compressed():
    start=time.monotonic();cpu=time.process_time();x=E.A226.load(4);r=json.load(open(Q/'results.json'));packets,storage=load_compressed();store=Donors(packets);receipt={ (r['c'],r['l']):r for r in map(json.loads,(P/'baseline.jsonl').read_text().splitlines())}
    assert sha(P/'baseline.jsonl')==json.load(open(P/'baseline.json'))['receiptSHA'];buildCPU=time.process_time()-cpu
    records=[];remapCPU=0.;groupCPU=0.;rawPaths=0;groupStats=collections.Counter();groupCodecOnlyCPU=0.
    for (c,l),ids,v in E.R.rows(r):
        t=time.process_time();raw=compressed_raw(c,l,x,store);h=digest(raw);remapCPU+=time.process_time()-t
        exp=receipt[c,l];assert h==exp['sha'] and len(raw)==exp['raw'];rawPaths+=len(raw)
        gate=Q250[c,l];out=dict(c=c,l=l,raw=len(raw),sha=h,decision=gate['reason'])
        if gate['reason']=='eligible':
            t=time.process_time();E.ERR=E.TOL=.01;g,I,N,st,row=E.plan(raw,E_bk['q'][c,l],float(E_bk['p'][c,l]))
            assert row['planSHA']==gate['planSHA']and row['eta']<=.005 and row['ambiguous']==0 and np.all(st>=0)
            t2=time.process_time();gstats=compress_group(raw,g,I,N,row);groupCodecOnlyCPU+=time.process_time()-t2;groupCPU+=time.process_time()-t
            out.update(gstats,planSHA=row['planSHA']);groupStats.update({k:v for k,v in gstats.items()if k!='groupSHA'})
        records.append(out)
    assert rawPaths==760436 and len(records)==426 and groupStats['groups']==47804 and groupStats['tagRecords']==103246
    rowswrite('compressed.jsonl',records);jsonwrite('compressed.json',dict(rawPaths=rawPaths,banks=len(records),priorBuildCPU=buildCPU,remapAndReceiptCPU=remapCPU,groupPlanAndCodecCPU=groupCPU,groupCodecOnlyCPU=groupCodecOnlyCPU,storage=storage,groupStorage=dict(groupStats),decoder=dict(hits=store.hits,misses=store.misses,maxCacheBanks=12,maxDecodedCacheBytes=store.maxDecodedBytes),totalCPU=time.process_time()-cpu,wall=time.monotonic()-start,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,receiptSHA=sha(P/'compressed.jsonl')))
def endpoint():
    start=time.monotonic();cpu=time.process_time();r=json.load(open(Q/'results.json'));bk=np.load(Q/'stage4-bank.npz');stats=collections.Counter();rows=[];active=np.zeros(3840);phaseI=np.zeros((320,2,6));phaseN=phaseI.copy();free=np.zeros(3840);tCodec=0.;tNPZ=0.
    for (c,l),ids,v in E.R.rows(r):
        mask=v[:,3]>0;ii=ids[mask];vv=v[mask];a=np.column_stack((ii[:,2:5],vv[:,2:4]));cols=pkt(a)
        t=time.process_time();blob=C.encode(cols);rr=unpkt(blob);tCodec+=time.process_time()-t;assert np.array_equal(a,rr)
        t=time.process_time();nb=npzsize(seed=cols[0],branch=cols[1],I=cols[2],N=cols[3]);tNPZ+=time.process_time()-t
        s=rr[:,0].astype(int);k=rr[:,2].astype(int);i,n=rr[:,3:5].T
        for sd,kk,iv,nv in zip(s,k,i,n):active[sd]+=nv*A[c];phaseI[c,l,kk]+=iv;phaseN[c,l,kk]+=nv
        tr=int(np.sum(n*A[c]<1));stats.update(paths=len(a),trace=tr,codecBytes=len(blob),npzSameFieldsBytes=nb,rawMinimalBytes=sum(x.nbytes for x in cols),oldFloatBytes=a.nbytes)
        rows.append(dict(c=c,l=l,paths=len(a),trace=tr,rawSHA=digest(a),codecSHA=hashlib.sha256(blob).hexdigest(),codecBytes=len(blob),npzSameFieldsBytes=nb))
    assert stats['paths']==493438 and stats['trace']==452199 and np.array_equal(phaseI,bk['phaseI']) and np.array_equal(phaseN,bk['phaseN'])
    activeErr=float(np.max(abs(active-bk['active'])/np.maximum(bk['initial'],1e-250)));assert activeErr<3e-12
    freeStats=collections.Counter()
    for z in r['freeFiles']:
        f=Q/z['file'];assert sha(f)==z['sha'];a=np.load(f)['rows'];c,l,s,k,n=a.T;assert np.all(k==s.astype(int)%6)and np.all(n>0)
        cols=((c*2+l).astype('<u2'),s.astype('<u2'),n.astype('<f8'));blob=C.encode(cols);bb,ss,nn=C.decode(blob);rr=np.column_stack((bb//2,bb%2,ss,ss%6,nn));assert np.array_equal(a,rr)
        for cc,sd,nv in zip(c.astype(int),s.astype(int),n):free[sd]+=nv*A[cc]
        freeStats.update(rows=len(a),codecBytes=len(blob),npzSameFieldsBytes=npzsize(bank=cols[0],seed=cols[1],N=cols[2]),rawMinimalBytes=sum(x.nbytes for x in cols))
    freeErr=float(np.max(abs(free-bk['free'])/np.maximum(bk['initial'],1e-250)));assert freeErr<3e-12
    rowswrite('endpoint.jsonl',rows);jsonwrite('endpoint.json',dict(active=dict(stats),free=dict(freeStats),codecCPU=tCodec,npzCPU=tNPZ,globalActiveError=activeErr,globalFreeError=freeErr,phaseIExact=True,phaseNExact=True,wall=time.monotonic()-start,totalCPU=time.process_time()-cpu,peakRSSKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,receiptSHA=sha(P/'endpoint.jsonl')))
def preflight():
    metadata=json.load(open(D/'Q-144/results.json'))['dataHashes'];cache=Path('/tmp/q144-source-cache')
    sourceStatus={f:dict(requiredSHA=h,present=(cache/f).is_file(),actualSHA=sha(cache/f)if (cache/f).is_file()else None)for f,h in metadata.items()}
    f=np.load(S/'carrier-4.npz');bk=np.load(Q/'stage4-bank.npz');report=json.load(open(S/'carrier.json'))
    assert sha(S/'carrier-4.npz')==report['steps'][3]['sample']['sha'];assert report['accepted']==24600.
    day=json.load(open(D/'Q-132/held.json'))['case']['day'];js="import {orbit,OB,DAY} from "+json.dumps((D/'Q-11/energy/thermal.mjs').as_uri())+";const [sec,dt,d,t0]=process.argv.slice(1).map(Number);let r=[];for(let t=0;t<sec;){let h=Math.min(dt,sec-t),tm=t0+t+h/2,o=orbit(d+tm/DAY);r.push([h,tm,o.ls,o.swNormal,OB]);t+=h;}console.log(JSON.stringify(r));"
    def force(t):return json.loads(subprocess.check_output(['node','--input-type=module','-e',js,'200','50',str(day),str(t)]))
    prev=force(24400.);assert prev==[r['record']for r in report['steps']];future=force(24600.)
    # Q226 stage4 q is corrected prephase. Final vapor can be updated algebraically;
    # but corrected ground/energy/aerosol stocks and exact optical query inputs are absent.
    q=bk['q'].copy();q[:,:,6]=q[:,:,5]-bk['phaseI'].sum(axis=2);assert np.all(q[:,:,6]>=0)
    def weighted(a):return float(np.longdouble(A)@np.sum(a.astype(np.longdouble),axis=tuple(range(1,a.ndim))))
    pools=dict(airIceKg=weighted(f['I']),activeN=weighted(f['N']),freeU=weighted(f['U']),groundN=weighted(f['Ng']),groundWaterKg=weighted(f['s'][:,0]),waterKg=weighted(f['q'][:,:,5]))
    corrected=dict(airIceKg=weighted(bk['phaseI']),activeN=weighted(bk['phaseN']),waterKg=weighted(q[:,:,5]),activeSourceTagN=float(math.fsum(bk['active'])),freeReleasedSourceTagN=float(math.fsum(bk['free'])),groundedSourceTagN=float(math.fsum(bk['ground'])),maxBulkDelta=float(np.max(abs(bk['bulkDelta']))))
    # Naive replacement is NOT an accepted physical checkpoint.
    jsonwrite('preflight.json',dict(status='NO-GO next dynamic carrier; pinned optical cache absent; no retrieval attempted',cache=sourceStatus,acceptedPooledTime=24600.,pooledEndpointFields=['q','s','I','N','U','Ng'],pooledEndpointSHA={k:digest(f[k])for k in ('q','s','I','N','U','Ng')},actualPriorForcingExact=True,nextActualOrbitalMidpointForcing=future,lastActualOpticalQueryKinds=report['steps'][3]['info']['kinds'],lastActualOpticalQueryCount=report['steps'][3]['info']['positiveCohorts'],lastActualLargeOpticalQueryCount=len(report['steps'][3]['info']['large']),opticalProviderFiles={str(f.relative_to(D)):sha(f)for f in [D/'Q-192/provider.py',D/'Q-144/model.py',D/'Q-172/table.py',D/'Q-178/accelerator.py']},pooled=pools,conditional=corrected,naiveAirIceDeltaKg=corrected['airIceKg']-pools['airIceKg'],naiveActiveNDelta=corrected['activeN']-pools['activeN'],naiveTotalAirWaterDeltaKg=corrected['waterKg']-pools['waterKg'],Q226MissingCorrectedEndpointFields=['surface s incl energy/water exchange','complete U free aerosol stock','complete Ng ground aerosol stock'],scope='actual orbital records only; no next radiation, velocities, transport or stage accepted'))
E_bk=np.load(Q/'stage4-bank.npz')
if __name__=='__main__':
    {'baseline':baseline,'compressed':compressed,'endpoint':endpoint,'preflight':preflight}[sys.argv[1]]()
