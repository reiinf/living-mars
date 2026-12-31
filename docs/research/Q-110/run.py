"""Read exact IX & observation refs, compute support and admissions; no world mutations."""
from model import *
import hashlib

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def weighted(v,a):return float(np.sum(v*a,dtype=np.longdouble))
def main():
    ds,v,valid,ar=source_data();poltab,pol=polar_overlap(ds,valid);w=v[:,:,0];w0=np.where(valid,w,0.);sig=v[:,:,2];areaKnown=weighted(valid,ar);totalC=weighted(w0,ar);knownFrac=areaKnown/A
    # Overlap potential of one hypothetical GRS lineage with descriptive
    # mapped units, NOT a proof of shared mineral water or overlapping radar volumes.
    valfine=np.repeat(np.repeat(w0,20,axis=0),20,axis=1);par=np.broadcast_to(area_rows(720,1440)[:,None],pol.shape)
    for r in poltab:
        k=r['code'];m=pol==k;r['GRSWaterEquivalentCoefficientM2']=weighted(valfine[m],par[m]);r['conditional_Q56ScaleKg']=r['GRSWaterEquivalentCoefficientM2']*80.
    snap=json.loads((HERE/'snapshot.json').read_text());last=snap['snapshots'][-1];native=dict(shape=[36,72],observedCells=int(valid.sum()),unknownCells=int(valid.size-valid.sum()),areaM2=A,coveredAreaM2=areaKnown,unknownAreaM2=A-areaKnown,coveredPlanetFraction=knownFrac,coefficientM2=totalC,coveredWeightedMassFraction=totalC/areaKnown,
    uncertaintyEnvelopeM2=[weighted(np.where(valid,np.maximum(0.,w-sig),0.),ar),weighted(np.where(valid,w+sig,0.),ar)],observedConcentrationMinMax=[float(np.nanmin(w)),float(np.nanmax(w))],lowLatCoverageOnly=bool(np.all(~valid[(abs(87.5-5*np.arange(36))>60),:])))
    fields=dict(native_area=ar,native_observed=valid,native_WtFraction=w,native_SigmaStat=v[:,:,1],native_SigmaCorrection=v[:,:,2])
    meshinfo={};siteinfo={s['id']:dict(context=x['context'],IX=s,meshes={})for s,x in zip(last['sites'],snap['sites'])}
    q56arch=json.loads((P/'Q-56/results.json').read_text());q65arch=json.loads((P/'Q-65/results.json').read_text())
    # Explicit density/thickness/access axes and matched Q56/Q65 scale.
    cases=[(1600,.5,0.),(1600,0.,.1),(1600,.1,.1),(1200,.5,.1),(1600,.5,.1),(1600,1.,.1),(1600,.5,1.),(1600,1.,1.)]
    for n in (320,1280):
        me,m=mesh(n);a=me['area'];sa=me['quadratureArea'];su=me['support'];co=me['coefficient'];info=dict(exactAreaM2=float(a.sum()),quadratureAreaM2=float(sa.sum()),exactCoefficientIntegralM2=weighted(co,a),
          quadratureCoveredAreaM2=weighted(su,sa),approximateCoveredAreaUsingExactAreasM2=weighted(su,a),coverageBiasM2=weighted(su,a)-weighted(su,sa),maxSampledAreaRelativeDeviation=float(np.max(abs(sa/a-1))),entirelyUnknownCells=int((su==0).sum()),partiallyCoveredCells=int(((su>0)&(su<1)).sum()),fullySampledCells=int((su==1).sum()),scenarios=[])
        fields.update({f'm{n}_{k}':v for k,v in me.items()})
        for rho,d,f in cases:
            h=admit('conditional_GRS',['GRS_NEAR_SURFACE_POOL'],n,density=rho,thickness=d,accessible_fraction=f);W=h['water'];mass=weighted(W,a);idx=len(info['scenarios']);fields[f'm{n}_bank{idx}']=W
            info['scenarios'].append(dict(density=rho,thickness=d,accessible_fraction=f,totalKg=mass,GELmm=mass/A,minimumMaximumColumnKgM2=[float(W.min()),float(W.max())],unknownInitialKg=weighted(W[h['unknown']],a[h['unknown']])))
        actual=q65.spatial(n,scenario='warm');matched=fields[f'm{n}_bank4'];q65zero=q65.spatial(n,wfrac=0.)
        # Actual Q56 executed at days=0 (instantaneous dry reservoir thermal
        # projection) and separate one-day zero input with active heat/mixing.
        one=q56.run(level=2 if n==320 else 3,frac=.1,days=0,sub=2)
        z=q56.run(level=2 if n==320 else 3,frac=0.,days=1,sub=2)
        # Heldout three genuine cells (full, partial, missing GRS support), actual
        # Q65 finite surface/vertical operator 120s; zero/inherited bank controls.
        inds=[int(np.flatnonzero(su==1)[0]),int(np.flatnonzero((su>0)&(su<1))[0]),int(np.flatnonzero(su==0)[0])]
        hs=[]
        for frac in (0.,.1):
            h=q65.run(n=n,wfrac=frac,seconds=120.,dt=60.,only=inds)
            hs.append(dict(indices=inds,frac=frac,initialWaterKg=h['initialWaterKg'],final=h['final'],waterResidualRelative=h['globalResidualRelative'][1],expectedSelectedBankKg=weighted((matched if frac else np.zeros(n))[inds],a[inds])))
        # Reconstruct existing archived stock if available, without adding it.
        stats=[c['stockKg'] for c in q56arch['cases']if c['n']==n and c['frac']==.1 and c['rho']==1600 and c['depth']==.5]
        arc65=[c['initialWaterKg']for c in q65arch['cases']if c['n']==n and c['wfrac']==.1]
        info['actualLineageControl']=dict(Q65ArrayExact=bool(np.array_equal(matched,actual['water'])),Q65ZeroArrayExact=bool(np.array_equal(q65zero['water'],np.zeros(n))),Q56ReproducedInitialStockKg=one['stockKg'],Q56PostInstantPhasesKg={k:one['final'][k]for k in ('vaporKg','iceKg','liquidKg')},Q56OneDayZeroInitialAndFinalKg=[z['stockKg'],z['final']['vaporKg'],z['final']['iceKg'],z['final']['liquidKg'],z['grossMovedVaporKg']],Q56HistoricalMatchedStockKg=stats,Q65HistoricalMatchedStockKg=arc65,Q65Heldout120s=hs)
        # Actual Q65 initial array via all archived states (dry + seeded are
        # alternative allocations from same finite pool, not additional source).
        if n==320:
            qs=[]
            with np.load(P/'Q-65/spatial.npz')as f:
                for i,c in enumerate(q65arch['cases']):
                    q=f[f'case{i}_q0'];s=f[f'case{i}_s0'];W=q[:,:,5].sum(axis=1)+s[:,0,0];ref=q65zero['water'] if c['wfrac']==0 else matched
                    qs.append(dict(case=i,expectedClass='zero'if c['wfrac']==0 else 'same GRS bank',maxAbsColumnErrorKgM2=float(np.max(abs(ref-W))),integratedKg=weighted(W,a),recordedInitialWaterKg=c['initialWaterKg']))
            info['actualLineageControl']['Q65ArchivedPartitions']=qs
        dry=admit('dry_shadow',[],n);fields[f'm{n}_dryImport']=dry['water'];assert dry['water'].sum()==0.
        for s in last['sites']:
            lat,lon=s['lat'],s['lon'];i=site_cell(lat,lon,m);x=siteinfo[s['id']];nw=x['context']['waterEquivalent'];x['meshes'][str(n)]=dict(index=i,exactCellAreaM2=float(a[i]),assignedQuadratureAreaM2=float(sa[i]),sampledGRSSupportFraction=float(su[i]),GRSCoefficientFullCell=float(co[i]),meanMolaHeightM=float(me['terrainM'][i]),Q56ConditionalColumnKgM2=float(matched[i]),Q56ConditionalCellMassKg=float(matched[i]*a[i]))
            if 'nativeComparison'not in x:
                j=int((90-lat)//5);k=int((lon+180)//5);nativeW=80*w[j,k];x['nativeComparison']=dict(index=[j,k],areaM2=float(ar[j,k]),actualSmoothedWEHFraction=float(w[j,k]),conditionalKgM2=float(nativeW),initialIXScenarioKgM2=s['initialWaterKgM2'],algebraicThicknessMIfSelectedDensityAndAccessMatchedIX=s['initialWaterKgM2']/(160.*w[j,k]),note='not inferred thickness, no calibration or equality/overlay of inventories')
        meshinfo[str(n)]=info
    np.savez_compressed(HERE/'support.npz',**fields)
    sources=['IX_LOCAL_V7_V9','IX_AIR','GRS_WEH','NORTH_SHARAD_POLAR_MATERIAL','USGS_POLAR_UNITS','MOLA','SWIM','Q53_BANK','Q56_BANK','Q65_BANK']
    guards={}
    for source in sources:
        try:admit('dry_shadow',[source]);guards[source]=False
        except GateError:guards[source]=True
    for s in (['Q53_BANK','Q56_BANK'],['Q56_BANK','Q65_BANK'],['GRS_NEAR_SURFACE_POOL','IX_LOCAL_V7_V9'],['GRS_NEAR_SURFACE_POOL','NORTH_SHARAD_POLAR_MATERIAL']):
        try:admit('conditional_GRS',s,density=1600,thickness=.5,accessible_fraction=.1);guards['+'.join(s)]=False
        except GateError:guards['+'.join(s)]=True
    # Include explicitly actual snapshot-derived reservoir facts. Four dry
    # weights sum to genesis pressure + deep reserve; none represents H2O.
    canon=dict(age=last['age'],observedUTC=last['observedUTC'],wetDiagnosticFraction=last['wetDiagnosticFraction'],areaOfThreeScenarioSupportM2=3.,equalWeightWetEquivalentM2=sum(s['coverageFraction']for s in last['sites']),physicalPlanetWetAreaM2=None,globalWaterStockKg=None,localInitialTotalOfThreeSeparate1m2BooksKg=sum(s['initialWaterKgM2']for s in last['sites']),localFinalPhaseBookKg={k:sum(s[k+'KgM2']for s in last['sites'])for k in ('ice','liquid','vapor')},globalDryMassSpecies=snap['drySpecies'],oxygenVolPercent=last['oxygenVolPercent'],geology=last['geology'],dryWeightsMbarEq={k:sum(v.values())for k,v in last['atmosphericStateWeightMbarEq'].items()})
    output=dict(scope='observational support + conditional noncanonical mass admission gate; no global H2O inference',registry=REGISTRY,canonical=canon,native=native,polargeologyOverlap=poltab,siteComparison=list(siteinfo.values()),meshes=meshinfo,guards=guards,inputs={str(p.relative_to(REPO)):sha(p)for p in (REPO/'data/world.json',REPO/'data/observation-clock.json',REPO/'src/world.js',REPO/'src/hydrology.js',REPO/'src/atmosphere.js',REPO/'src/ice-context.js',REPO/'assets/ice-context/index.json',P/'Q-53/mesh-320.npz',P/'Q-53/mesh-1280.npz',P/'Q-59/terrain-320.npz',P/'Q-59/terrain-1280.npz',P/'Q-53/remap.py',P/'Q-56/model.py',P/'Q-56/results.json',P/'Q-65/model.py',P/'Q-65/results.json',P/'Q-65/spatial.npz',P/'Q-48/planet-water/results.json',HERE/'snapshot.json')},supportSHA=sha(HERE/'support.npz'))
    (HERE/'results.json').write_text(json.dumps(output,sort_keys=True,indent=2,allow_nan=False)+'\n');return output
if __name__=='__main__':
    r=main();print(r['canonical']);print(r['native']);print(r['polargeologyOverlap'][-1]);
    for n,v in r['meshes'].items():print(n,v['coverageBiasM2'],v['scenarios'][4],v['actualLineageControl'])
