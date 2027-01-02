"""Non-generating checks of exact recorded route amounts and physical attribution.
Sampled independent raw suboperator replay crosschecked against all-step route
ledger; all per-band net ground changes exactly recovered independently from
states. This is a finite conditional zonal model, not regional snowfall forecast.
"""
from pathlib import Path
import numpy as np,json,hashlib,sys
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,doc):
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(doc,indent=2,allow_nan=False));tmp.replace(p)
def compact():
    d=json.loads((P/'continue-index.json').read_text());assert d['status'] in ('complete','fail closed','bounded checkpoint')
    if (P/'route-index.json').exists():return
    rows=[]
    for i in range(0,len(d['chunks']),4):
        group=d['chunks'][i:i+4];arr={};old=[]
        for c in group:
            fn=P/f"route-sol{c['sol']:02}.npz";h=sha(fn)
            if 'route' in c:assert c['route']['sha']==h and c['route']['bytes']==fn.stat().st_size
            with np.load(fn,allow_pickle=False) as a:arr[f"sol{c['sol']:02}"]=a['route'].copy()
            old.append(fn)
        fn=P/f"route{group[0]['sol']:02}-{group[-1]['sol']:02}.npz";np.savez_compressed(fn,**arr);assert fn.stat().st_size<800000
        with np.load(fn,allow_pickle=False) as a:
            assert set(a.files)==set(arr)
            for k,v in arr.items():assert np.array_equal(a[k],v)
        rows.extend(dict(sol=c['sol'],file=fn.name,sha=sha(fn),bytes=fn.stat().st_size,key=f"sol{c['sol']:02}",originalSha=sha(old[j])) for j,c in enumerate(group))
    save(P/'route-index.json',rows)
    for ch,row in zip(d['chunks'],rows):ch['route']=row
    save(P/'continue-index.json',d)
    for c in d['chunks']:(P/f"route-sol{c['sol']:02}.npz").unlink()
def audit():
    compact();d=json.loads((P/'continue-index.json').read_text());ri=json.loads((P/'route-index.json').read_text());assert len(ri)==len(d['chunks']);weights=q.W*q.AREA
    firstState=None;checks=0;worst=0.;gmax=0.;sm=0.;per=[];phase=[];previous=None;arrs={};totals=np.zeros((q.N,4));northPositiveHalf=0;northPositiveEnd=0;bareAll=np.zeros((q.N,4));bareCases=np.zeros(q.N,dtype=int);bareMax=np.zeros(q.N)
    idx=lambda k:d['keys'].index(k)
    for c,route in zip(d['chunks'],ri):
        assert c['sol']==route['sol'] and c['route']==route;assert sha(P/route['file'])==route['sha'];assert (P/route['file']).stat().st_size==route['bytes']<800000;checks+=3
        with np.load(P/route['file'],allow_pickle=False) as a:rt=a[route['key']]
        with np.load(P/c['file'],allow_pickle=False) as a:
            p=c.get('entryPrefix','');states=a[p+'states'];rec=a[p+'records'];stats=a[p+'stats'];samples={int(k):a[p+'stage_'+str(k)] for k in a[p+'sampleIdx']}
        assert rt.shape==(len(rec),2,q.N,3) and np.all(np.isfinite(rt)) and np.all(rt[:,:,:,:2]>=0);checks+=rt.size
        if firstState is None:firstState=states[0].copy()
        if previous is not None:assert np.array_equal(previous,states[0]);checks+=1
        previous=states[-1].copy()
        dg=states[1:,:,9]-states[:-1,:,9];local=rt[:,:,:,1:].sum(axis=(1,3));res=np.max(abs(dg-local));worst=max(worst,float(res));assert res<1e-9;checks+=local.size
        globalRoute=rt.sum(1).transpose(0,2,1)@q.W
        residual=globalRoute-stats[:,[idx('upperFall'),idx('groundSnow'),idx('surfaceDm')]]
        gmax=max(gmax,float(np.max(abs(residual))));assert np.max(abs(residual))<1e-10;checks+=residual.size
        # Independently archived phase endpoints provide exact per-half budget
        # without calling the instrumentation or reconstructing a stale row.
        keys=d['stageKeys'];p1=keys.index('P1');p2=keys.index('P2');c1=keys.index('C1');rad=keys.index('RAD')
        for k,raw in samples.items():
            direct=np.stack((raw[p1,:,9]-raw[c1,:,9],raw[p2,:,9]-raw[rad,:,9]))
            delta=direct-rt[k,:,:,1:].sum(2);sm=max(sm,float(np.max(abs(delta))));assert np.max(abs(delta))<1e-9;checks+=delta.size
        # No inference from global snowfall at zero north; check actual half
        # phase stock. Nonnegative route and changes, no ghost ground mass.
        half=states[:-1,:,9]+rt[:,0,:,1:].sum(2)
        assert np.min(half)>=-1e-9;checks+=half.size
        northPositiveHalf+=int(np.sum(np.any(half[:,q.lat>0]>1e-10,axis=1)))
        northPositiveEnd+=int(np.sum(np.any(states[1:,q.lat>0,9]>0,axis=1)))
        direct=rt[:,:,:,2];byband=np.stack((rt[:,:,:,0].sum((0,1)),rt[:,:,:,1].sum((0,1)),np.maximum(direct,0).sum((0,1)),np.minimum(direct,0).sum((0,1))),axis=1)
        totals+=byband
        # Exact bare endpoint stock, nonzero gross pathway can still occur.
        bare=(states[:-1,:,9]==0)&(states[1:,:,9]==0)
        barePerStep=np.stack((rt[:,:,:,0].sum(1),rt[:,:,:,1].sum(1),np.maximum(direct,0).sum(1),np.minimum(direct,0).sum(1)),axis=2)
        barePerStep=np.where(bare[:,:,None],barePerStep,0.)
        assert np.max(abs(barePerStep[:,:,1:].sum(2)))<1e-9;checks+=bare.size
        bareAll+=barePerStep.sum(0);bareCases+=np.sum(bare&(barePerStep[:,:,1]>0),axis=0);bareMax=np.maximum(bareMax,barePerStep[:,:,1].max(0))
        def region(mask):
            b=weights[mask]@byband[mask]
            ground=float(weights[mask]@(states[-1,mask,9]-states[0,mask,9]));rr=float(b[1:].sum()-ground)
            # Near opposing-flux cancellation, a tolerance scaled only to net
            # ground differences is ill-conditioned. Measure the independently
            # checked sum of absolute per-step endpoint discrepancies, then add
            # an explicit floating-point accumulation allowance based on gross
            # route magnitude and differences (not total planetary inventory).
            residualBound=float(weights[mask]@np.abs(dg[:,mask]-local[:,mask]).sum(0))
            roundoff=float(128*np.finfo(float).eps*(np.sum(abs(b[1:]))+weights[mask]@np.abs(dg[:,mask]).sum(0)))
            assert abs(rr)<=residualBound+roundoff+1e-4
            return dict(upperFallKg=float(b[0]),groundSnowKg=float(b[1]),directDepositionKg=float(b[2]),directSublimationKg=float(b[3]),netGroundKg=ground,aggregateResidualKg=rr,absoluteStepResidualBoundKg=residualBound,grossAccumulationRoundoffAllowanceKg=roundoff)
        per.append(dict(sol=c['sol'],north=region(q.lat>0),south=region(q.lat<0),global_=region(np.ones(q.N,dtype=bool)),cloudKg=c['metrics']['cloudGlobalKg']))
        arrs[c['sol']]=rt
    # Compare independent uncached physical substate audit on selected actual
    # steps. No same capture helper is called here.
    independent=json.loads((P/'settling.json').read_text());replayCount=0;maxInd=0.
    for row in independent['selected']:
        rt=arrs[row['sol']][row['localStep']];measured=np.zeros_like(rt)
        for sub in row['suboperators']:
            if sub['operator']=='settle':k=0 if sub['layer']==1 else 1
            elif sub['operator']=='surface':k=2
            else:continue
            i,b=sub['half'],sub['band'];assert 0<=i<2 and 0<=b<q.N;measured[i,b,k]+=sub['amount']
        diff=np.max(abs(rt-measured));maxInd=max(maxInd,float(diff));assert diff==0.;checks+=rt.size;replayCount+=1
    def aggregate(mask):
        v=weights[mask]@totals[mask]
        return dict(upperFallKg=float(v[0]),groundSnowKg=float(v[1]),directDepositionKg=float(v[2]),directSublimationKg=float(v[3]),netGroundKg=float(v[1:].sum()),snowShareOfNetGround=float(v[1]/v[1:].sum()) if v[1:].sum()>0 else None,groundSnowPressureContributionPa=float(-q.q.G*v[1]/q.AREA),directDepositionPressureContributionPa=float(-q.q.G*v[2]/q.AREA),directSublimationPressureContributionPa=float(-q.q.G*v[3]/q.AREA),netGroundPressureContributionPa=float(-q.q.G*v[1:].sum()/q.AREA))
    # Gross deposition and gross sublimation count separate directions;
    # phase cycles are not extra net atmosphere loss.
    out=dict(scope="all accepted steps, two actual phase subcalls per band; exact independent endpoint and sampled uncached packet checks; not field snowfall validation",checks=checks,maxLocalGroundResidualKgM2=worst,maxGlobalPathResidualKgM2=gmax,maxSampleHalfResidualKgM2=sm,independentSelectedSteps=replayCount,maxIndependentPathDifference=maxInd,positiveNorthAfterFirstHalfAbove1eMinus10KgM2=northPositiveHalf,positiveNorthAfterAcceptedEndpoint=northPositiveEnd,north=aggregate(q.lat>0),south=aggregate(q.lat<0),global_=aggregate(np.ones(q.N,dtype=bool)),bands=[dict(latitude=float(q.lat[i]),**{k:float(v)for k,v in zip(('upperFallKgM2','groundSnowKgM2','directDepositionKgM2','directSublimationKgM2'),totals[i])},bareEndpointSnowKgM2=float(bareAll[i,1]),bareEndpointDirectDepositionKgM2=float(bareAll[i,2]),bareEndpointDirectSublimationKgM2=float(bareAll[i,3]),bareEndpointSnowMacroCount=int(bareCases[i]),bareEndpointMaximumSnowMacroKgM2=float(bareMax[i]))for i in range(q.N)],sols=per)
    # Independent net pressure from actual endpoint mass. Gross falling ice
    # only matters when it enters/remains on ground, upper settling internal.
    # Independent accepted endpoint mass and ground changes: no dependency
    # on prior summary or the current retreat diagnostic.
    p=lambda v:float(q.q.G*(q.W@v[:,[0,1,2,4,5,6]].sum(axis=1)))
    globalDelta=p(previous)-p(firstState)
    northDelta=float(-q.q.G*(q.W[q.lat>0]@(previous[q.lat>0,9]-firstState[q.lat>0,9])))
    southDelta=float(-q.q.G*(q.W[q.lat<0]@(previous[q.lat<0,9]-firstState[q.lat<0,9])))
    assert abs(out['global_']['netGroundPressureContributionPa']-globalDelta)<1e-8
    assert abs(out['north']['netGroundPressureContributionPa']-northDelta)<1e-8
    assert abs(out['south']['netGroundPressureContributionPa']-southDelta)<1e-8
    out['checks']+=3;save(P/'pathway-verification.json',out);print('pathway checks',out['checks'],out['north'],out['south'],out['global_'],'independent',replayCount,maxInd,flush=True)
if __name__=='__main__':audit()
