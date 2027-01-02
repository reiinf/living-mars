"""Conservative route/pressure reconstruction, explicitly observed southern
retreat and exact uncached physics replays. No extrapolation of an unseen zero."""
from pathlib import Path
import numpy as np, json, hashlib
from audit import P,q,W,G,ext,SCALARS,iv
from retention import read,sha

def run():
    doc=json.loads((P/'continue-index.json').read_text())
    prior=json.loads((P.parent/'Q-278/continue-index.json').read_text())
    last=prior['chunks'][-1]
    with np.load(P.parent/'Q-278'/last['file'],allow_pickle=False) as x:
        prev=x['states'][-1].copy()
    initial=prev.copy()
    counts=0;worst=0.;worstP=0.;events={};replay={};raw={};daily=[];data={};n=q.N
    transitions=np.zeros((n,4),int)
    countsP=np.zeros(3,int);minDP=float('inf');maxDP=float('-inf');countsSol=np.zeros(3,int);afterExhaust={};zonal={}
    names=('positiveToZeroMacro','zeroToPositiveMacro','netLossMacro','halfPotentialZero')
    gweights=W*q.AREA
    startk=prior['steps'];nsteps=0
    candidateRows={}
    for c in doc['chunks']:
        s,rec,route=read(P,c)
        assert np.array_equal(prev,s[0]);prev=s[-1].copy();counts+=1
        with np.load(P/c['file'],allow_pickle=False) as arc:
            stats=arc[c.get('entryPrefix','')+'stats']
        data[c['sol']]=(s,rec,route,stats)
        assert np.array_equal(rec[:,4],np.arange(startk+nsteps,startk+nsteps+len(rec)));nsteps+=len(rec);counts+=len(rec)
        # Exact mass from loaded atmospheric gas and airborne CO2.
        z=G*s[:,:,[0,1,2,4,5,6]].sum(axis=2);p=z@W
        x=route[:,:,:,1];d=route[:,:,:,2]
        directDep=np.maximum(d,0);directSub=np.minimum(d,0)
        allPaths=np.stack([x,directDep,directSub],axis=-1) 
        deltaGround=np.diff(s[:,:,9],axis=0)
        r=deltaGround-allPaths.sum((1,3))
        worst=max(worst,float(np.max(abs(r))));assert np.max(abs(r))<1e-9;counts+=r.size
        pp=-G*(allPaths.sum(axis=1).transpose(0,2,1)@W)
        rp=np.diff(p)-pp.sum(1)
        worstP=max(worstP,float(np.max(abs(rp))));assert np.max(abs(rp))<1e-9;counts+=len(rp)
        pa=np.diff(p)
        minDP=min(minDP,float(pa.min()));maxDP=max(maxDP,float(pa.max()))
        countsP += [np.count_nonzero(pa<0), np.count_nonzero(pa==0), np.count_nonzero(pa>0)]
        countsSol += np.array([p[-1]<p[0],p[-1]==p[0],p[-1]>p[0]],int)
        kd=np.array([p[0],p[-1]])
        assert abs(kd[1]-c['metrics']['P'])<1e-9;counts+=1
        ggeom=q.geometry(*q.unpack(s[-1]));zonePaths=-G*allPaths.sum((0,1))*W[:,None]
        assert np.max(abs(zonePaths.sum(0)-pp.sum(0)))<1e-8;counts+=3
        daily.append(dict(sol=c['sol'],Pstart=float(p[0]),Pend=float(p[-1]),pathsPa=pp.sum(0).tolist(),pathPressureByBandPa=zonePaths.tolist(),groundTendK=ggeom['Tg'].tolist(),groundStart=s[0,:,9].tolist(),groundEnd=s[-1,:,9].tolist(),positiveSouthBands=q.lat[(q.lat<0)&(s[-1,:,9]>0)].tolist(),positiveNorthBands=q.lat[(q.lat>0)&(s[-1,:,9]>0)].tolist(),cloudKg=c['metrics']['cloudGlobalKg'],globalGroundS=float(gweights[q.lat<0]@s[-1,q.lat<0,9]),activeForcingLs=float(q.END[int(rec[-1,2])])))
        for i,k in enumerate(rec):
            if k[3]-k[1]<=1e-7:zonal[int(k[2])]=(float(q.END[int(k[2])]),z[i+1].copy(),float(p[i+1]))
        for b in range(n):
            bef=s[:-1,b,9];aft=s[1:,b,9]
            masks=[(bef>0)&(aft==0),(bef==0)&(aft>0),(bef>0)&(aft<bef)]
            # Near-zero in first-half route is a *candidate* only. Replayed
            # actual P1 and P2 stages classify exact physical stock transitions.
            m1=bef+route[:,0,b,1:].sum(axis=1)
            maskhalf=(bef>0)&(m1<=1e-9)&(route[:,0,b,2]<0)
            for k,mask in zip(names,masks+[maskhalf]):
                ix=np.flatnonzero(mask);transitions[b,names.index(k)]+=len(ix)
                if len(ix):
                    i=int(ix[0]);key=(k,b)
                    if key not in events:
                        events[key]=dict(type=k,latitude=float(q.lat[b]),band=b,sol=c['sol'],localStep=i,globalStartingStep=int(rec[i,4]),activeForcingLs=float(q.END[int(rec[i,2])]),tStart=float(rec[i,0]),h=float(rec[i,1]),beforeKgM2=float(bef[i]),afterKgM2=float(aft[i]),PbeforePa=float(p[i]),PafterPa=float(p[i+1]))
                    if k=='halfPotentialZero':
                        # All potentially first-half zero candidates are
                        # replayed (do not equate 1e-9 with exhausted).
                        for i in ix:candidateRows.setdefault((c['sol'],int(i)),set()).add(b)
            if ('positiveToZeroMacro',b) in events:
                ev=events['positiveToZeroMacro',b]
                # Detect any stock return strictly AFTER observed exhaustion.
                i=ev['localStep']+1 if c['sol']==ev['sol'] else 0
                sub=s[i:,b,9]
                if sub.size:
                    a=afterExhaust.setdefault(str(float(q.lat[b])),dict(endpoints=0,positiveEndpoints=0,maxKgM2=0.))
                    a['endpoints']+=len(sub)-(1 if c['sol']>ev['sol'] else 0)
                    a['positiveEndpoints']+=int(np.sum(sub[1:]>0) if c['sol']>ev['sol'] else np.sum(sub>0))
                    a['maxKgM2']=max(a['maxKgM2'],float(np.max(sub)))
    assert nsteps==doc['steps']-doc['sourceSteps'];counts+=1
    # Include first event of every direction/band. Full uncached replay and
    # actual P1/P2 phase stage stock; no roundoff-based event classification.
    for event in events.values():candidateRows.setdefault((event['sol'],event['localStep']),set()).add(event['band'])
    trueFirstHalf=[];confirmedExhaustions=[];confirmedStarts=[]
    for (sol,i),bands in sorted(candidateRows.items()):
        s,rec,route,stats=data[sol]
        A,U,M=q.unpack(s[i]);B,V,Z,st,stages,keys,*_=ext.step(A,U,M,float(rec[i,1]),q.SOL[int(rec[i,2])],strict=True,conditional=True,extend=True)
        assert np.array_equal(q.pack(B,V,Z),s[i+1]);assert np.array_equal(np.array([st[k] for k in SCALARS]+st['contacts']),stats[i]);counts+=2
        dd=dict(zip(keys,stages));assert np.max(abs(dd['P1'][:,9]-s[i,:,9]-route[i,0,:,1:].sum(1)))<1e-9
        assert np.max(abs(dd['P2'][:,9]-dd['P1'][:,9]-route[i,1,:,1:].sum(1)))<1e-9;counts+=2*n
        eventKey=f'sol{sol:02}step{i:02}'
        raw[eventKey+'_stages']=stages.copy()
        raw[eventKey+'_state']=np.stack((s[i],s[i+1]))
        raw[eventKey+'_record']=rec[i].copy()
        rr=dict(sol=sol,localStep=i,globalStartingStep=int(rec[i,4]),key=eventKey,exactEndpoint=True,exactStats=True,phaseBefore=s[i,:,9].tolist(),P1=dd['P1'][:,9].tolist(),P2=dd['P2'][:,9].tolist())
        replay[sol,i]=rr
        for b in bands:
            # Physical phase endpoint, not subtraction-derived zero.
            for half,pre,post in [(0,s[i,b,9],dd['P1'][b,9]),(1,dd['P1'][b,9],dd['P2'][b,9])]:
                if (pre>0 and post==0) or (pre==0 and post>0):
                    a0=iv.independent(dd['C1' if half==0 else 'RAD'],True)
                    a1=iv.independent(dd['P1' if half==0 else 'P2'],True)
                    # Air/ground state bracket includes settling and phase calls.
                    # Not necessarily pure isolated pre-surface state.
                    table=confirmedExhaustions if post==0 else confirmedStarts
                    table.append(dict(latitude=float(q.lat[b]),sol=sol,localStep=i,globalStartingStep=int(rec[i,4]),activeLs=float(q.END[int(rec[i,2])]),half=half,preKgM2=float(pre),postKgM2=float(post),bracketGroundTbeforeK=float(a0['Tg'][b]),bracketGroundTafterK=float(a1['Tg'][b]),bracketPco2BeforePa=float(a0['pc'][b,0]),bracketPco2AfterPa=float(a1['pc'][b,0]),directDmKgM2=float(route[i,half,b,2]),snowKgM2=float(route[i,half,b,1]),rawKey=eventKey))
            if s[i,b,9]>0 and dd['P1'][b,9]==0: trueFirstHalf.append(dict(latitude=float(q.lat[b]),sol=sol,localStep=i,globalStartingStep=int(rec[i,4]),activeLs=float(q.END[int(rec[i,2])]),half=0,preKgM2=float(s[i,b,9]),postKgM2=0.))
    for e in events.values():
        rr=replay[e['sol'],e['localStep']]
        b=e['band'];e['actualHalfStockKgM2']=[rr['phaseBefore'][b],rr['P1'][b],rr['P2'][b]];e['rawKey']=rr['key']
        if e['type']=='positiveToZeroMacro':assert rr['P2'][b]==0;counts+=1
        if e['type']=='zeroToPositiveMacro':assert rr['P2'][b]>0;counts+=1
    # Complete matched bins only. Prior actual endpoints included to close
    # bin at Q278-Q280 boundary. No interpolation or terrain fit.
    for c in prior['chunks']:
        s,rec,_=read(P.parent/'Q-278',c)
        z=G*s[:,:,[0,1,2,4,5,6]].sum(axis=2);p=z@W
        for i,k in enumerate(rec):
            if k[3]-k[1]<=1e-7:
                assert int(k[2]) not in zonal;zonal[int(k[2])]=(float(q.END[int(k[2])]),z[i+1].copy(),float(p[i+1]));counts+=1
    obs=json.loads((P/'observations.json').read_text())
    outobs=[]
    for row in obs['rows']:
        lo,hi=row['LsRange'];ii=np.flatnonzero((q.END>=lo)&(q.END<hi))
        if not len(ii) or not all(i in zonal for i in ii):continue
        pp=np.array([zonal[i][2]for i in ii]);zz=np.stack([zonal[i][1] for i in ii])
        assert abs(np.median(pp)-row['correctedGlobalMedianPa'])<1e-9;counts+=1
        sr={}
        for site,lat in {'VL1':22.27,'VL2':47.64}.items():
            b=int(np.argmin(abs(q.lat-lat)));sr[site]=dict(modelBand=float(q.lat[b]),modelBandMedianPa=float(np.median(zz[:,b])),observed=row['sites'].get(site),coverage=row['siteCoverage'][site])
        outobs.append(dict(LsRange=[lo,hi],n=len(ii),globalMedianPa=float(np.median(pp)),nearestBandOnly=sr))
    paths=np.array([x['pathsPa']for x in daily]).sum(0)
    assert abs(paths.sum()-(daily[-1]['Pend']-daily[0]['Pstart']))<1e-8;counts+=1
    edge=next((x for x in events.values() if x['type']=='positiveToZeroMacro' and x['latitude']==-55),None)
    regimes=[]
    if edge:
        for name,rows in [('beforeS55Exhaustion',[x for x in daily if x['sol']<edge['sol']]),('afterS55Exhaustion',[x for x in daily if x['sol']>edge['sol']])]:
            if rows:
                byband=np.array([x['pathPressureByBandPa'] for x in rows]).mean(0)
                regimes.append(dict(name=name,sols=[x['sol'] for x in rows],n=len(rows),pressurePaPerSol=float(byband.sum()),pathPressureByBandPaPerSol=byband.tolist()))
                assert abs(byband.sum()-sum(x['Pend']-x['Pstart']for x in rows)/len(rows))<1e-8;counts+=1
    np.savez_compressed(P/'retreat-replay.npz',**raw)
    assert (P/'retreat-replay.npz').stat().st_size<800000
    out=dict(scope="18 zonal bands, actually accepted finite trajectory. Exact stock exhaustion is model event, not real Mars geography or instant within solver. All pressure routes derive atmospheric weight, with airborne solids loaded; not a thermal perturbation experiment. Viking local vs latitude-band proxy only.",checks=counts,maxGroundRouteResidualKgM2=worst,maxPressureRouteResidualPa=worstP,openingGround=initial[:,9].tolist(),finalGround=prev[:,9].tolist(),latitude=q.lat.tolist(),steps=nsteps,macroPressureSignCounts=countsP.tolist(),macroPressureDeltaMinPa=minDP,macroPressureDeltaMaxPa=maxDP,solPressureSignCounts=countsSol.tolist(),pathPressureTotalPa=paths.tolist(),perSolPa=(paths/len(daily)).tolist(),pressureSignOrder=['negative','zero','positive'],pathOrder=['snow','directDeposition','directSublimation'],transitionCountNames=names,transitions=transitions.tolist(),events=list(events.values()),firstHalfConfirmed=trueFirstHalf,confirmedPhaseExhaustions=confirmedExhaustions,confirmedPhaseStarts=confirmedStarts,realizedS55ExhaustionRegimes=regimes,postExhaustion=afterExhaust,exactUncachedReplays=list(replay.values()),nearestBandComparisons=outobs,daily=daily)
    (P/'retreat.json').write_text(json.dumps(out,indent=2,allow_nan=False));print("events",counts,nsteps,countsP,paths,[(x['type'],x['latitude'],x['sol'],x['localStep'])for x in events.values()]);print("Exhaustion",afterExhaust)
if __name__=='__main__':run()
