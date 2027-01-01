"""Actual pressure extrema and first positive steps. No fitted seasonal curve.
Independent signed ground route budget and selected uncached replay."""
import json,numpy as np
from audit import P,q,ext,SCALARS
from retention import read,sha
def run():
    j=json.loads((P/'continue-index.json').read_text())
    w=q.W;g=q.q.G
    prev=None;allrows=[];sols=[];selected={};checks=0;worst=0.;best=None
    def select(label,row):
        selected[label]=row
    for c in j['chunks']:
        s,rec,route=read(P,c)
        if prev is not None:assert np.array_equal(prev,s[0]);checks+=1
        prev=s[-1].copy()
        gas=s[:,:,[0,4]].sum(2)@w;inert=s[:,:,[1,5]].sum(2)@w;cloud=s[:,:,[2,6]].sum(2)@w
        pp=g*(gas+inert+cloud)
        direct=route[:,:,:,2];snow=route[:,:,:,1]
        paths=np.stack((snow.sum(1),np.maximum(direct,0).sum(1),np.minimum(direct,0).sum(1)),axis=2)*(-g*w[None,:,None])
        d=np.diff(pp);res=d-paths.sum((1,2))
        assert np.max(abs(res))<1e-9;worst=max(worst,float(np.max(abs(res))));checks+=len(rec)
        for i,r in enumerate(rec):
            row=dict(sol=c['sol'],localStep=i,globalStartingStep=int(r[4]),start=float(r[0]),end=float(r[0]+r[1]),activeLs=float(q.END[int(r[2])]),PBeforePa=float(pp[i]),PAfterPa=float(pp[i+1]),deltaPa=float(d[i]),pathsPa=paths[i].sum(0).tolist(),gasDeltaPa=float(g*(gas[i+1]-gas[i])),inertDeltaPa=float(g*(inert[i+1]-inert[i])),cloudDeltaPa=float(g*(cloud[i+1]-cloud[i])),bandPathsPa=paths[i].tolist())
            assert abs(sum(row[k]for k in ('gasDeltaPa','inertDeltaPa','cloudDeltaPa'))-row['deltaPa'])<1e-9;checks+=1
            allrows.append(row)
        daily=dict(sol=c['sol'],PBeforePa=float(pp[0]),PAfterPa=float(pp[-1]),deltaPa=float(pp[-1]-pp[0]),pathsPa=paths.sum((0,1)).tolist(),bandPathsPa=paths.sum(0).tolist(),positiveMacros=int(np.count_nonzero(d>0)),negativeMacros=int(np.count_nonzero(d<0)),zeroMacros=int(np.count_nonzero(d==0)),positivePressureMacroPa=float(d[d>0].sum()),negativePressureMacroPa=float(d[d<0].sum()))
        assert abs(sum(daily['pathsPa'])-daily['deltaPa'])<1e-8;checks+=1
        sols.append(daily)
    # Previous window already had small local rises. Record the observed
    # antecedent; don't claim first ever positive macro at Q278's opening.
    oldP=P.parent/'Q-263';old=json.loads((oldP/'continue-index.json').read_text())
    oldFirst=None;oldLast=None;oldPositive=0;oldDailyPositive=0;prevOld=None
    for c in old['chunks']:
        os,orec,ort=read(oldP,c)
        if prevOld is not None:assert np.array_equal(os[0],prevOld);checks+=1
        prevOld=os[-1].copy()
        op=g*(os[:,:,[0,1,2,4,5,6]].sum(2)@w);od=np.diff(op)
        oldPositive+=int((od>1e-9).sum());oldDailyPositive+=int(op[-1]-op[0]>1e-9)
        for i in np.flatnonzero(od>1e-9):
            if oldFirst is None:oldFirst=dict(sol=c['sol'],localStep=int(i),activeLs=float(q.END[int(orec[i,2])]),deltaPa=float(od[i]))
        oldLast=dict(sol=c['sol'],localStep=len(orec)-1,activeLs=float(q.END[int(orec[-1,2])]),deltaPa=float(od[-1]),PAfterPa=float(op[-1]))
    assert abs(oldLast['PAfterPa']-allrows[0]['PBeforePa'])<1e-9;checks+=1
    # Uncached exact preceding step endpoint and scalar ledger.
    oc=old['chunks'][-1];of=oc.get('entryPrefix','')
    with np.load(oldP/oc['file'],allow_pickle=False) as a:
        ob=a[of+'states'][-2].copy();oa=a[of+'states'][-1].copy();orr=a[of+'records'][-1].copy();ost=a[of+'stats'][-1].copy()
    A,U,M=q.unpack(ob);B,V,Z,stats,*_=ext.step(A,U,M,float(orr[1]),q.SOL[int(orr[2])],strict=True,conditional=True,extend=True)
    # Previous archive was generated in a different runtime; exact source and
    # opening continuity are mandatory, but report cross-runtime replay honestly.
    oldReplayed=q.pack(B,V,Z);oldStats=np.array([stats[k]for k in SCALARS]+stats['contacts'])
    ds=np.abs(oldReplayed-oa);dst=np.abs(oldStats-ost)
    stockCols=[0,1,2,4,5,6,9];energyCols=[3,7,8]
    assert np.max(ds[:,stockCols])<1e-10 and np.max(ds[:,energyCols])<2e-6 and np.max(dst)<2e-7
    exact=bool(np.array_equal(oldReplayed,oa) and np.array_equal(oldStats,ost));checks+=3
    previous=dict(sourceSha=sha(oldP/'continue-index.json'),positiveMacros=oldPositive,positiveSols=oldDailyPositive,firstMacroRise=oldFirst,lastMacro=oldLast,lastMacroExactReplay=exact,lastMacroReplayBounded=True,lastMacroReplayStockAbsMax=float(np.max(ds[:,stockCols])),lastMacroReplayEnergyAbsMax=float(np.max(ds[:,energyCols])),lastMacroReplayScalarAbsMax=float(np.max(dst)),sourceEndpointContinuityExact=True)
    # Strict exact signs in floating-point representation; separately count
    # changes larger than numeric error bound (1e-9 Pa).
    def first(rows,threshold):return next((r for r in rows if r['deltaPa']>threshold),None)
    firstMacro=first(allrows,1e-9);firstSol=first(sols,1e-9)
    firstStrictMacro=first(allrows,0);firstStrictSol=first(sols,0)
    endpoints=np.array([allrows[0]['PBeforePa']]+[r['PAfterPa']for r in allrows])
    imin=int(np.argmin(endpoints))
    minimum=dict(endpoint=imin,P=float(endpoints[imin]),before=allrows[imin-1] if imin else None,after=allrows[imin] if imin<len(allrows) else None)
    if firstMacro:
        i=allrows.index(firstMacro)
        for k,r in zip(('beforeFirstRise','firstRise','afterFirstRise'),[allrows[i-1] if i else None,allrows[i],allrows[i+1] if i+1<len(allrows) else None]):
            if r:select(k,r)
    if minimum['before']:select('beforeMinimum',minimum['before'])
    if minimum['after']:select('afterMinimum',minimum['after'])
    if firstSol:
        block=[r for r in allrows if r['sol']==firstSol['sol']]
        select('firstRisingSolInitial',block[0]);select('firstRisingSolFinal',block[-1])
    # Exact uncached endpoint + scalar replay; additionally independent raw
    # ground changes by band on each selected macro.
    replays={};proof=[]
    for label,row in selected.items():
        key=(row['sol'],row['localStep'])
        if key in replays:
            replays[key]['labels'].append(label);continue
        c=j['chunks'][key[0]-1];i=key[1];f=c.get('entryPrefix','')
        with np.load(P/c['file'],allow_pickle=False) as a:
            before=a[f+'states'][i].copy();after=a[f+'states'][i+1].copy();rr=a[f+'records'][i].copy();saved=a[f+'stats'][i].copy()
        A,U,M=q.unpack(before);B,V,Z,stats,*_=ext.step(A,U,M,float(rr[1]),q.SOL[int(rr[2])],strict=True,conditional=True,extend=True)
        assert np.array_equal(q.pack(B,V,Z),after) and np.array_equal(np.array([stats[k]for k in SCALARS]+stats['contacts']),saved);checks+=2
        groundDelta=after[:,9]-before[:,9];assert np.max(abs(-g*w*groundDelta-np.array(row['bandPathsPa']).sum(1)))<1e-9;checks+=q.N
        item=dict(labels=[label],sol=key[0],localStep=key[1],globalStartingStep=int(rr[4]),exactEndpoint=True,exactScalarLedger=True)
        replays[key]=item;proof.append(item)
    # Before/after minimum conservation pressure attribution, not thermal causality.
    def regime(rows):
        if not rows:return None
        total=np.sum([r['pathsPa']for r in rows],axis=0);dp=sum(r['deltaPa']for r in rows)
        assert abs(np.sum(total)-dp)<1e-8
        return dict(macros=len(rows),start=rows[0]['start'],end=rows[-1]['end'],deltaPa=float(dp),pathsPa=total.tolist(),PBeforePa=rows[0]['PBeforePa'],PAfterPa=rows[-1]['PAfterPa'])
    changes=[]
    for i in range(1,len(allrows)):
        a,b=allrows[i-1],allrows[i]
        if (a['deltaPa']>1e-9)!=(b['deltaPa']>1e-9):changes.append(dict(sol=b['sol'],localStep=b['localStep'],beforeDeltaPa=a['deltaPa'],afterDeltaPa=b['deltaPa'],positiveAfter=b['deltaPa']>1e-9))
    out=dict(scope='all accepted macro endpoints and entire sols. Absolute global atmospheric loading; no continuous intrastep minimum and no real observed pressure minimum. Threshold1e-9Pa also record exact sign; pressure path attribution conservation not counterfactual thermal cause.',checks=checks,previousWindow=previous,maxPathResidualPa=worst,minimum=minimum,minimumInterior=0<imin<len(allrows),firstMacroRise=firstMacro,firstSolRise=firstSol,firstStrictMacroRise=firstStrictMacro,firstStrictSolRise=firstStrictSol,positiveMacros=sum(r['deltaPa']>1e-9 for r in allrows),positiveSols=sum(s['deltaPa']>1e-9 for s in sols),beforeMinimum=regime(allrows[:imin]),afterMinimum=regime(allrows[imin:]),signChanges=changes,perSol=sols,exactReplays=proof)
    (P/'pressure-turnover.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('turnover',checks,'minimum',minimum['P'],imin,'positive macros',out['positiveMacros'],'positive sols',out['positiveSols'],'replays',len(proof),'first rise',None if not firstMacro else (firstMacro['sol'],firstMacro['localStep'],firstMacro['deltaPa']))
if __name__=='__main__':run()
