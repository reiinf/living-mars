#!/usr/bin/env python3
"""Archive-only Q329 mass/energy ledger; no integrations, no new physics, no fitted coefficients."""
from pathlib import Path
import argparse, hashlib, io, json, ast
import numpy as np
Q=Path(__file__).parent
G=3.71;R=3389500.;A=4*np.pi*R**2;YEAR=686.98;DT=YEAR*86400/1374
W=np.diff(np.sin(np.deg2rad(np.arange(-90,91,5))))/2
OP=[0,30,60,90,120,135,145,160,166,185,210]
PINS={'docs/research/Q-75/model.py':'d9c8844a5a6a751b35be29e1d9f913cffa760d8144dabff771744f533b55db9f',
'docs/research/Q-70/model.py':'2f264af593515f032ede4b523634b086e473645cadb985f175f9efa3df52e3de',
'docs/research/Q-70/forcing.mjs':'b981cf6242d81345a44a570977bac9ddd4844197ffca0461f689ac687749485c',
'docs/research/Q-11/energy/thermal.mjs':'e765172ae02f35f82f4b57f9840f8e9aa23561ddbcb8c0939cc9484b1ad613ef',
'docs/research/Q-75/results.json':'68deae79449e7fedd3355469515590b09a4f217d7fdb7e9a300a506c93c93b4a',
'docs/research/Q-70/observations.json':'1024a1715c26ff51e529d170b674a7008f3fc212f978ed3ab40cacbefc8ff067',
'docs/research/Q-75/nominal-series-manifest.json':'2c6cffd50c00ec0809b67087d864fd00bb053b6f5bd8a8abcd7e61b5acc6f6cc'}
def sha(b):return hashlib.sha256(b).hexdigest()
def pinned(path,want):
    b=path.read_bytes()
    if sha(b)!=want:raise ValueError(f'wrong input bytes: {path}')
    return b
def ledger_model(root):
    inputs={k:pinned(root/k,v) for k,v in PINS.items()}
    report=json.loads(inputs['docs/research/Q-75/results.json'])
    for k in ('docs/research/Q-75/model.py','docs/research/Q-70/model.py','docs/research/Q-70/forcing.mjs','docs/research/Q-11/energy/thermal.mjs'):
        assert report['sourceSha'][k]==PINS[k]
    r=next(o for o in report['runs'] if o.get('kappa')==1e7 and o.get('stepsPerYear')==1374 and o.get('phase'))
    assert r['status']=='pass' and r['years']==3 and r['retries']==0 and r['substeps']==3*1374
    man=json.loads(inputs['docs/research/Q-75/nominal-series-manifest.json']);streams={k:[] for k in man['arrays']}
    for p in man['chunks']:
        with np.load(io.BytesIO(pinned(root/'docs/research/Q-75'/p['name'],p['sha'])),allow_pickle=False) as d:
            for k,v in streams.items():v.append(d[k])
    a={k:np.concatenate(v) for k,v in streams.items()}
    for k,v in a.items():
        spec=man['arrays'][k]
        assert list(v.shape)==spec['shape'] and sha(v.tobytes())==spec['sha']
    y=a['columns'];ls=a['Ls']
    assert len(ls)==1374 and np.all(np.diff(ls)>0) and np.array_equal(ls,y[:,0]) and np.isfinite(y).all()
    # Independently identify which sorted rows were consecutive in the actual final run.
    # Q11 orbit at day 0 has Ls 251°, NOT zero. Sorting the stored nodes introduced a
    # jump across the start/end of model-year at Ls 251. Exclude only nonconsecutive
    # raw-step pairs; all Q329 prescribed points 0–210 lie on one chronological run.
    mean=np.mod(np.mod(np.arange(1,1375)*YEAR/1374,YEAR)/YEAR+1,1)*2*np.pi
    eccentric=mean.copy()
    for _ in range(8):eccentric-=(eccentric-.0934*np.sin(eccentric)-mean)/(1-.0934*np.cos(eccentric))
    expected=(np.rad2deg(2*np.arctan2(np.sqrt(1+.0934)*np.sin(eccentric/2),np.sqrt(1-.0934)*np.cos(eccentric/2)))+251)%360
    rawindex=np.argsort(expected);assert np.max(abs(expected[rawindex]-ls))<1e-10
    contiguous=np.diff(rawindex)==1
    assert np.count_nonzero(~contiguous)==1
    def col(k):return y[:,1+36*k:1+36*(k+1)]
    c,i,m,T,Ta,p=(col(k) for k in (0,1,2,3,4,5))
    assert min(c.min(),i.min(),m.min())>=0
    # Reuse only the four pure arithmetic enthalpy definitions from the SHA-checked Q70 source.
    # Never import/run its integrator, top-level grid, or root solvers.
    source=ast.parse(inputs['docs/research/Q-70/model.py'].decode());names={'derivatives','latent','hs','hg'}
    ds=[n for n in source.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert set(n.name for n in ds)==names
    ns={'np':np,'CP':735.,'TR':150.,'RT':8.31446261815324/.0440095,'TT':216.592}
    exec(compile(ast.Module(body=ds,type_ignores=[]),'Q70-pinned-pure-enthalpy','exec'),ns)
    C=250*np.sqrt(YEAR*86400/np.pi);used=m>0
    assert np.all((T[used]>=85)&(T[used]<=200))
    eps=np.zeros_like(m);eps[used]=m[used]*ns['hs'](T[used])
    Eg=(c+i)*ns['hg'](Ta);Ec=C*(T-150);En=Eg+Ec+eps
    mass=(c+m)@W;inert=i@W;south=m[:,:18]@W[:18];north=m[:,18:]@W[18:]
    resid_mass=np.max(abs(mass-2.83e16/A));pres=np.max(abs(p-G*(c+i)));cap=np.stack([north,south],axis=1)*A/1e15
    assert resid_mass<1e-8 and pres<1e-9 and np.ptp(inert)<1e-9 and np.max(abs(cap-a['capE15']))<1e-12
    assert np.max(abs(p@W-a['globalPressurePa']))<1e-8
    globalE=En@W;olr=y[:,-2];asr=y[:,-1];net=asr-olr
    assert np.all(olr>=0) and np.all(asr>=0)
    ec=np.diff(globalE)-net[1:]*DT;maxerr=float(abs(ec[contiguous]).max())
    if maxerr>1e-4:raise ValueError('global archive energy closure failed')
    ids=np.array([int(np.argmin(abs(ls-x))) for x in OP]);assert np.max(abs(ls[ids]-OP))<=.4 and np.all(np.diff(ids)>0) and np.all(contiguous[ids[0]:ids[-1]])
    controls={'protocolSha256':sha((Q/'PROTOCOL.md').read_bytes()),'sourceCommit':'d0d69fdc98b8754d75d18a59c2b79b0d09dca9a2','inputSHA256':{**PINS,**{'docs/research/Q-75/'+o['name']:o['sha'] for o in man['chunks']}},
       'archiveModel':'Q75A last year 1374 accepted macrosteps, no retries in source run','forcingEarthYearDays':YEAR,'macrostepSeconds':DT,'surfaceAreaM2':A,'slabCapacityJm2PerK':float(C),
       'archiveMassMaxResidualKgM2':float(resid_mass),'archiveInertGlobalRangeKgM2':float(np.ptp(inert)),'inertAllColumnsBitwiseStationary':bool(np.array_equal(i,np.broadcast_to(i[0],i.shape))),'archiveTotalPressureMaxResidualPa':float(pres),'capE15MaxResidual':float(np.max(abs(cap-a['capE15']))),
       'maxAdjacentChronologicalGlobalEnergyResidualJm2':maxerr,
       'excludedNonchronologicalSortedPairLs':[[float(ls[j]),float(ls[j+1])] for j in np.flatnonzero(~contiguous)],
       'sourceLastYearResiduals':{k:r[k] for k in ('massClosureKgM2','inertClosureKgM2','energyClosureJm2','energyCumulativeRelative','phaseEnergyClosureJm2','phaseMassClosureKgM2')},
       'unsupported':'regional radiation/sensible flux, horizontal enthalpy transport, actual gross phase and gas transports NOT stored in archive. No new integrations.'}
    return controls,ls,ids,c,i,m,Eg,Ec,eps,En,asr,olr
def cum(x,b):return float(x@W[b])*A
def ave(x,b):return float(x@W[b]/W[b].sum())
def phases(ls,ids):return [{'requestedLs':theta,'actualLs':float(ls[k]),'index':int(k)} for theta,k in zip(OP,ids)]
def gross_lower(d,b):
    # Units kg (positive and negative contributions summed separately by time AND ring).
    return float(np.maximum(d[:,b],0).sum(axis=0)@W[b]*A),float(np.maximum(-d[:,b],0).sum(axis=0)@W[b]*A)
def perregion(b,ls,ids,c,i,m,Eg,Ec,eps,En):
    b=np.asarray(b);area=float(A*W[b].sum());rows=[]
    for theta,k in zip(OP,ids):
        rows.append(dict(targetLs=theta,actualLs=float(ls[k]),surfaceCO2_kg=cum(m[k,b],b),surfaceCO2_mean_kg_m2=ave(m[k,b],b),gasCO2_kg=cum(c[k,b],b),
          inert_kg=cum(i[k,b],b),columnCO2_kg=cum(c[k,b]+m[k,b],b),airSensible_J=cum(Eg[k,b],b),substrateSensible_J=cum(Ec[k,b],b),iceStoredEnthalpy_J=cum(eps[k,b],b),totalEnthalpy_J=cum(En[k,b],b)))
    def diff(x,k,j):return cum(x[j,b]-x[k,b],b)
    def interval(k,j):
        dm=diff(m,k,j);dc=diff(c,k,j);imp=diff(c+m,k,j);ip=diff(i,k,j)
        dep,sub=gross_lower(np.diff(m[k:j+1],axis=0),b)
        err=abs(dep-sub-dm)
        if abs(imp-dc-dm)>100 or err>100:raise ValueError('regional phase ledger does not close')
        return dict(firstLs=float(ls[k]),lastLs=float(ls[j]),daysEarth=float((j-k)*DT/86400),macrosteps=int(j-k),netIce_kg=dm,deltaGasCO2_kg=dc,netHorizontalCO2Import_kg=imp,netHorizontalInertImport_kg=ip,
          netIce_mean_kg_m2=dm/area,netHorizontalCO2Import_mean_kg_m2=imp/area,endpointResolvedDepositionLowerBound_kg=dep,endpointResolvedSublimationLowerBound_kg=sub,
          lowerBoundDifferenceVsNetResidual_kg=err,gasStockPlusIceTransportResidual_kg=float(abs(imp-dc-dm)),deltaAirSensible_J=diff(Eg,k,j),deltaSubstrateSensible_J=diff(Ec,k,j),deltaIceStoredEnthalpy_J=diff(eps,k,j),deltaTotalEnthalpy_J=diff(En,k,j))
    intervals=[interval(k,j) for k,j in zip(ids,ids[1:])]
    z=m[:,b]@W[b];peak=int(np.argmax(z));assert ids[0]<=peak<=ids[-1]
    return dict(latitudes=[int(-90+5*b[0]),int(-85+5*b[-1])],area_m2=area,stocks=rows,intervals=intervals,
      seasonPeak={'Ls':float(ls[peak]),'CO2Mass_kg':float(z[peak]*A),'CO2AreaMean_kg_m2':float(z[peak]*A/area)},beginningToPeak=interval(ids[0],peak),peakTo210=interval(peak,ids[-1]))
def old_observation_controls(ls,m):
    ans=[]
    for lo,hi,phase,target,error,quantity,year in [(-60,-50,135,171,171*.12,'kg/m²','SOY'),(-60,-50,145,164,164*.12,'kg/m²','FOY'),(-90,-50,160,6.6,.6,'1e15 kg','two-year HEND'),(-90,-60,166,6.1,.6,'1e15 kg','reported HEND')]:
        b=np.arange((lo+90)//5,(hi+90)//5);j=int(np.argmin(abs(ls-phase)))
        ix=np.flatnonzero(abs(np.arange(len(ls))-j)<10*86400/DT);v=m[ix][:,b]@W[b]
        v=v/W[b].sum() if quantity=='kg/m²' else v*A/1e15
        ans.append(dict(region=[lo,hi],Ls=phase,windowLs=[float(ls[ix[0]]),float(ls[ix[-1]])],n=len(ix),quantity=quantity,sourceYear=year,observed=target,uncertaintyOperational=error,
          model20DayMean=float(v.mean()),differenceVsLowerEdge=float(v.mean()-(target-error)),doNotDifferenceAcrossYearsOrMasks=True))
    return ans
def run(root):
    assert sha((Q/'PROTOCOL.md').read_bytes())=='b7ac42cd4fe960548fa418f8c1b03472dd49db91b2b15041ff29256b09d90800'
    ctl,ls,ids,c,i,m,Eg,Ec,eps,En,asr,olr=ledger_model(root)
    a=perregion(range(6,8),ls,ids,c,i,m,Eg,Ec,eps,En) # 50–60S
    b=perregion(range(0,6),ls,ids,c,i,m,Eg,Ec,eps,En) # 60–90S
    z=perregion(range(0,8),ls,ids,c,i,m,Eg,Ec,eps,En) # 50–90S
    # Third remainder ensures interface and global horizontal mass closure, but has no HEND comparison.
    r=np.arange(8,36);interfaces=[];global_energy=[];E=En@W
    for j,(k,l) in enumerate(zip(ids,ids[1:])):
        q=a['intervals'][j];s=b['intervals'][j];t=z['intervals'][j]
        d=c[l]+m[l]-c[k]-m[k];rnet=float(d[r]@W[r]*A)
        # Independently calculate wider boundary imports from total mass difference on either side.
        n60=float((c+m)[l,:6]@W[:6]*A-(c+m)[k,:6]@W[:6]*A)
        n50=float((c+m)[l,:8]@W[:8]*A-(c+m)[k,:8]@W[:8]*A)
        residual=float(max(abs(n50-t['netHorizontalCO2Import_kg']),abs(n60-s['netHorizontalCO2Import_kg']),abs(n50-n60-q['netHorizontalCO2Import_kg'])))
        planetres=float(abs(q['netHorizontalCO2Import_kg']+s['netHorizontalCO2Import_kg']+rnet))
        # Source mass roundoff made visible; whole planet kg tolerance corresponds
        # to frozen area-normalized 1e-8 kg/m² guard, not new mass source.
        if residual>100 or planetres>A*1e-8:raise ValueError('cross-boundary import closure failed')
        interfaces.append(dict(targetPhase=[OP[j],OP[j+1]],netCO2Across60SIntoPolar_kg=n60,netCO2Across50SIntoBoth_kg=n50,netCO2IntoRemainder_kg=rnet,crossInterfaceResidual_kg=residual,globalHorizontalResidual_kg=planetres))
        absorbed=float(asr[k+1:l+1].sum()*DT);outgoing=float(olr[k+1:l+1].sum()*DT);delta=float(E[l]-E[k]);e=delta-absorbed+outgoing
        if abs(e)>.02:raise ValueError('season interval global energy closure failed')
        global_energy.append(dict(targetPhase=[OP[j],OP[j+1]],integratedASR_J_per_global_m2=absorbed,integratedOLR_J_per_global_m2=outgoing,deltaStoredEnergy_J_per_global_m2=delta,residual_J_per_global_m2=e))
    rings=[]
    for q in range(8):
        v=perregion([q],ls,ids,c,i,m,Eg,Ec,eps,En)
        rings.append({'latitudes':v['latitudes'],'seasonPeak':v['seasonPeak'],'surfaceCO2_mean_kg_m2_by_target_Ls':[o['surfaceCO2_mean_kg_m2'] for o in v['stocks']],
          'netIce_kg_by_interval':[o['netIce_kg'] for o in v['intervals']],'netHorizontalCO2Import_kg_by_interval':[o['netHorizontalCO2Import_kg'] for o in v['intervals']]})
    k,j=ids[0],ids[-1];delta=float(E[j]-E[k]);rad=float((asr[k+1:j+1]-olr[k+1:j+1]).sum()*DT);ctl['wholeSelectedSeasonEnergyResidualJm2']=delta-rad
    if abs(delta-rad)>.02:raise ValueError('full selected season energy closure failed')
    return {'controls':ctl,'phaseAnchors':phases(ls,ids),'regions':[a,b,z],'individualSouthernRings':rings,'crossBoundaryNetMass':interfaces,'globalRadiativeEnergy':global_energy,
      'repeatOldHENDControls':old_observation_controls(ls,m),'observationalDecision':'NOT EVALUATED: no verified same-year/matched-region multi-phase numerical mass series; do not infer observed temporal trend or identify physical cause'}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('repository',type=Path);args=p.parse_args()
    print(json.dumps(run(args.repository),indent=2,ensure_ascii=False,allow_nan=False))
