"""Finite carbon budget and exact global pressure-rate attribution.
Contemporary window and SHA-pinned Q263 route summaries; no local pressure
causality or counterfactual radiative inference, no parameter adjustment.
"""
from pathlib import Path
import sys,json,numpy as np
from retention import read,sha
P=Path(__file__).parent.resolve();sys.path.insert(0,str(P.parent/'Q-165'));from cached import q129 as q

def run():
    W=q.W*q.AREA;conv=q.q.G/q.AREA;checks=0;worst=0.;doc=json.loads((P/'continue-index.json').read_text());prev=None;sols=[];previousCarbon=None;maxCarbon=0.;band=np.zeros((q.N,4));
    for c in doc['chunks']:
        states,rec,rt=read(P,c);assert prev is None or np.array_equal(states[0],prev);checks+=1;prev=states[-1].copy()
        # Columns: [carbon gas, inert gas, suspended CO2, H] twice; ground
        # enthalpy and solid carbon mass. Track actual atmospheric gas/solid.
        gas=states[:,:,[0,4]].sum(2)@W;inert=states[:,:,[1,5]].sum(2)@W;airSolid=states[:,:,[2,6]].sum(2)@W;ground=states[:,:,9]@W;C=gas+airSolid+ground;pressure=(gas+inert+airSolid)*conv
        if previousCarbon is None:previousCarbon=C[0];initialPressure=pressure[0]
        res=C-previousCarbon;maxCarbon=max(maxCarbon,float(np.max(abs(res))));assert np.max(abs(res))<max(1000,abs(previousCarbon)*1e-12);checks+=len(res)
        assert abs(pressure[-1]-c['metrics']['P'])<1e-10;checks+=1
        direct=rt[:,:,:,2];by=np.stack((rt[:,:,:,0].sum((0,1)),rt[:,:,:,1].sum((0,1)),np.maximum(direct,0).sum((0,1)),np.minimum(direct,0).sum((0,1))),axis=1);band+=by
        for i in range(len(rec)):
            stock=states[i+1,:,9]-states[i,:,9];delta=rt[i,:,:,1:].sum((0,2));attributed=-conv*float(W@delta);actual=pressure[i+1]-pressure[i];err=abs(attributed-actual);worst=max(worst,float(err));assert err<1e-9;checks+=q.N+1
            assert np.max(abs(stock-delta))<1e-9
        routes=W@by;pa=-conv*routes[1:];deltaP=float(pressure[-1]-pressure[0]);assert abs(pa.sum()-deltaP)<1e-8;checks+=1
        sols.append(dict(sol=c['sol'],startPressurePa=float(pressure[0]),endPressurePa=float(pressure[-1]),globalPaChange=deltaP,carbonStartKg=float(C[0]),carbonEndKg=float(C[-1]),gasStartKg=float(gas[0]),gasEndKg=float(gas[-1]),solidAirStartKg=float(airSolid[0]),solidAirEndKg=float(airSolid[-1]),groundStartKg=float(ground[0]),groundEndKg=float(ground[-1]),inertStartKg=float(inert[0]),inertEndKg=float(inert[-1]),pathsKg=routes.tolist(),pathsPressurePa=pa.tolist()))
    # Independent comparison to previous archived exact route report.
    priorPath=P.parent/'Q-263/pathway-verification.json';prior=json.loads(priorPath.read_text());priorDoc=json.loads((P.parent/'Q-263/continue-index.json').read_text());prevPressure=json.loads((P.parent/'Q-263/pressure.json').read_text());curPressure=json.loads((P/'pressure.json').read_text());prevN=len(priorDoc['chunks']);n=len(sols)
    keys=['upperFallKgM2','groundSnowKgM2','directDepositionKgM2','directSublimationKgM2'];assert list(q.lat)==[x['latitude']for x in prior['bands']];checks+=q.N
    old=np.array([[x[k]for k in keys]for x in prior['bands']]);oldRates=-conv*(W[:,None]*old[:,1:])/prevN;curRates=-conv*(W[:,None]*band[:,1:])/n;change=curRates-oldRates
    oldTotal=oldRates.sum(0);curTotal=curRates.sum(0);dTotal=change.sum(0);priorDelta=prevPressure['globalNetPressurePa']/prevN;curDelta=curPressure['globalNetPressurePa']/n
    assert abs(oldTotal.sum()-priorDelta)<1e-8 and abs(curTotal.sum()-curDelta)<1e-8 and abs(dTotal.sum()-(curDelta-priorDelta))<1e-8;checks+=3
    # Independently validate all new aggregate paths against pathway audit.
    new=json.loads((P/'pathway-verification.json').read_text());nby=np.array([[x[k]for k in keys]for x in new['bands']]);assert np.allclose(nby,band,rtol=1e-12,atol=1e-12);checks+=band.size
    out=dict(scope='exact loaded global pressure mass attribution, no causal thermal counterfactual or station forecast. Positive delta between windows means falling pressure slowed. Snow vs deposition vs sublimation defined by actual routes to ground; upper fall remains suspended and does not change global pressure.',labels=['groundSnow','directDeposition','directSublimation'],priorSourceSha=sha(priorPath),priorSols=prevN,currentSols=n,priorGlobalPaPerSol=float(priorDelta),currentGlobalPaPerSol=float(curDelta),rateChangePaPerSol=float(curDelta-priorDelta),priorContributionsPaPerSol=oldTotal.tolist(),currentContributionsPaPerSol=curTotal.tolist(),changeContributionsPaPerSol=dTotal.tolist(),bands=[dict(latitude=float(q.lat[i]),priorPaPerSol=oldRates[i].tolist(),currentPaPerSol=curRates[i].tolist(),deltaPaPerSol=change[i].tolist(),deltaTotalPaPerSol=float(change[i].sum()))for i in range(q.N)],perSol=sols,maximumMassBudgetResidualKg=maxCarbon,maxPressureRouteResidualPa=worst,checks=checks)
    # Preserve the longer seasonal trend from SHA-pinned earlier reports.
    hist=[]
    for ver in (227,233,239,245,251,257,263):
        pp=P.parent/f'Q-{ver}'/'pressure.json';pr=json.loads(pp.read_text())
        for row in pr['regimes']:
            if not any(r['regime']==row['regime']for r in hist):hist.append(dict(row,reportSha=sha(pp)))
    for row in curPressure['regimes']:
        if not any(r['regime']==row['regime']for r in hist):hist.append(dict(row,reportSha=sha(P/'pressure.json')))
    out['seasonPressureRates']=hist
    (P/'pressure-cause.json').write_text(json.dumps(out,indent=2,allow_nan=False));print('pressure attribution',checks,worst,maxCarbon,out['priorGlobalPaPerSol'],out['currentGlobalPaPerSol'],out['changeContributionsPaPerSol'])
if __name__=='__main__':run()
