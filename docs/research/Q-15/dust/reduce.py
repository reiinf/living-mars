#!/usr/bin/env python3
"""Pressure-normalized vertical dust optical distribution, distinct from dust mass."""
import argparse, json, math, collections, statistics as st
from pathlib import Path
import numpy as np
from extract import read,group,sha
RGAS=188.92;G=3.71;N=12
# MCS 21.6μm extinction (km^-1) / atmospheric density gives an optical mass-specific
# proxy only; hydrostatic dτ/dp = β [km^-1] * R*T/(1000*g*p).
def integrate(ps,levels,extension=1.,sign=0):
    """Fixed pressure-cell dτ/dp, normalized p/ps bins bottom->top.
    Lowest missing interval may be homogeneously mixed at the bottom retrieved
    optical/density ratio (PDS method); extension=0/2 is sensitivity, not assertion.
    Above top retrieved interval not invented. Return optical τ not dust kg.
    """
    assert ps>0 and extension>=0 and sign in (-1,0,1)
    PP=[z['PRES'] for z in levels];assert all(PP[i]>PP[i+1]>0 for i in range(len(PP)-1))
    mids=[math.sqrt(PP[i]*PP[i+1]) for i in range(len(PP)-1)]
    hi=[PP[0]*math.exp(.0625),*mids];lo=[*mids,PP[-1]*math.exp(-.0625)]
    tau=np.zeros(N);direct=np.zeros(N);missing=np.zeros(N)
    def r(z):return max(0,z['DUST']+sign*z['DUST_ERR'])*max(1,z['T']+sign*z['T_ERR'])*RGAS/(1000*G*z['PRES'])
    def place(arr,a,b,rr):
        a,b=max(0,a),min(ps,b)
        if b<=a:return
        for i in range(N):
            # from lower pressure coordinates to high; array bottom (high p)→top.
            pl=ps*(1-(i+1)/N);ph=ps*(1-i/N)
            arr[i]+=rr*max(0,min(b,ph)-max(a,pl))
    for j,z in enumerate(levels):place(direct,lo[j],hi[j],r(z))
    bottomEdge=min(ps,hi[0]);place(missing,bottomEdge,ps,extension*r(levels[0]))
    tau=direct+missing;total=float(tau.sum());observed=float(direct.sum())
    if total<=0:return None
    return {'total':total,'observed':observed,'missing':float(missing.sum()),'missingFraction':float(missing.sum()/total),'bottomPressureFraction':bottomEdge/ps,'topPressureFraction':max(0,lo[-1])/ps,
            'weights':(tau/total).tolist(),'observedTauPer12':direct.tolist(),'missingTauPer12':missing.tolist()}
def actual(h,levels):
    # quality distinctions: corrected GQUAL=6, pressure climatology P_QUAL=9,
    # storm-corrected DUST_QUAL=2/3 retained separately, never strict primary.
    if h['DUST_QUAL'] not in (0,1,2,3) or h['P_QUAL'] not in (0,9):return None,'noReportedProfileOrPressure'
    ps=h['P_SURF'];err=h['P_SURF_ERR'];reported=h['DUST_COLUMN']
    if not (math.isfinite(ps) and ps>0 and reported>0 and h['DUST_COLUMN_ERR']>=0):return None,'nonpositiveColumnOrMissing'
    # Valid pressure-layer estimates only, do not bridge internal missing dust or T.
    valid=[(i,z) for i,z in enumerate(levels) if z['1']==0 and z['PRES']>0 and z['T']>0 and z['T_ERR']>=0 and z['DUST']>=0 and z['DUST_ERR']>=0 and z['ALT']>=0 and z['PRES']*math.exp(-.0625)<ps]
    if len(valid)<3:return None,'tooFewRetrievedLevels'
    if any(b[0]!=a[0]+1 for a,b in zip(valid,valid[1:])):return None,'internalMissingLevels'
    zs=[z for _,z in valid];b=integrate(ps,zs)
    if b is None:return None,'zeroIntegratedTau'
    closure=b['total']/reported-1
    # Compare independently reconstructed full τ with PDS full τ (includes same modeled
    # extension); this is a numerical consistency check, NOT independent validation
    # of unobserved lower dust. Strict 15% relative tolerance before shape analysis.
    if abs(closure)>.15:return None,'columnMismatch'
    a0=integrate(ps,zs,extension=0);a2=integrate(ps,zs,extension=2)
    if a0 is None:return None,'noObservedTau'
    weights=[b['weights'],a0['weights'],a2['weights']]
    for s in (-1,1):
        for ex in (0,1,2):
            c=integrate(ps,zs,extension=ex,sign=s)
            if c is not None:weights.append(c['weights'])
    if h['P_QUAL']==0 and err>=0:
        for altPs in (max(.001,ps-err),ps+err):
            for ex in (0,1,2):
                c=integrate(altPs,zs,extension=ex)
                if c is not None:weights.append(c['weights'])
    lower=lambda w:sum(w[:6]);lo=min(map(lower,weights));hi=max(map(lower,weights))
    # More informative *conditional* shape: split crossed by measured pressure range,
    # modeled lower gap <=35% optical depth, retrieved surface pressure error <=25%.
    # The choice is stricter than PDS publication, and thus may favor clear conditions.
    strict=(h['GQUAL']==0 and h['P_QUAL']==0 and h['DUST_QUAL'] in (0,1)
            and err>=0 and err/ps<=.25 and b['bottomPressureFraction']>=.5
            and b['missingFraction']<=.35)
    conditional=h['GQUAL']==0 and h['P_QUAL']==0 and h['DUST_QUAL'] in (0,1)
    return {**b,'reported':reported,'reportedErr':h['DUST_COLUMN_ERR'],'ratioMinusOne':closure,
        'lowestAltitudeKm':zs[0]['ALT'],'highestAltitudeKm':zs[-1]['ALT'],'nLevels':len(zs),
        'ext0Lower':lower(a0['weights']),'ext2Lower':lower(a2['weights']),'ext0Weights':a0['weights'],'ext2Weights':a2['weights'],'lowerSensitivity':[lo,hi],
        'splitCrossed':b['bottomPressureFraction']>=.5,'conditional':bool(conditional),'strict':bool(strict)},None
def qstats(v):
    if not len(v):return None
    a=np.asarray(v,dtype=float);p=np.quantile(a,[.1,.25,.5,.75,.9])
    return {'n':len(v),'min':float(a.min()),'p10':float(p[0]),'p25':float(p[1]),'median':float(p[2]),'p75':float(p[3]),'p90':float(p[4]),'max':float(a.max()),'mean':float(a.mean())}
def summarize(rows,kind):
    eligible=[r for r in rows if r['result'] and (kind=='all' or r['result'][kind])]
    cells={}
    for r in eligible:cells.setdefault(tuple(r['key']),[]).append(r)
    if not cells:return {'n':0,'cells':0,'observed':False}
    stx=[]
    for k,rs in cells.items():
        z=[r['result'] for r in rs]
        item={'key':k,'w':np.mean([a['weights'] for a in z],axis=0),'w0':np.mean([a['ext0Weights'] for a in z],axis=0),'w2':np.mean([a['ext2Weights'] for a in z],axis=0),
            'lower':st.mean(sum(a['weights'][:6]) for a in z),'ext0':st.mean(a['ext0Lower'] for a in z),'ext2':st.mean(a['ext2Lower'] for a in z),
            'lo':st.mean(a['lowerSensitivity'][0] for a in z),'hi':st.mean(a['lowerSensitivity'][1] for a in z),'missingFraction':st.mean(a['missingFraction'] for a in z),
            'pBottom':st.mean(a['bottomPressureFraction'] for a in z),'closure':st.mean(a['ratioMinusOne'] for a in z),'tau':st.mean(a['reported'] for a in z)}
        stx.append(item)
    # Equal occupied lon cells within individual 10° lat band, area weighting across
    # sampled lat bands. For combined seasons equal dates/time nodes where sampled.
    # No filling unknown bands; cells/coverage reported.
    by={}
    for x in stx:
        my,season,i,j,node=x['key'];by.setdefault((my,season,i,node),[]).append(x)
    wsum=0;ws=[np.zeros(N) for _ in range(3)];scalars=collections.defaultdict(float)
    for (my,season,i,node),xs in by.items():
        a=math.sin(math.radians(-80+i*10))-math.sin(math.radians(-90+i*10));wsum+=a
        for l,v in enumerate(('w','w0','w2')):ws[l]+=a*np.mean([x[v] for x in xs],axis=0)
        for v in ('lo','hi','missingFraction','pBottom','closure','tau'):scalars[v]+=a*st.mean(x[v] for x in xs)
    ww=[(w/wsum).tolist() for w in ws];scalars={k:v/wsum for k,v in scalars.items()}
    ll=lambda k:qstats([x[k] for x in stx])
    return {'n':len(eligible),'cells':len(cells),'latDateTimeBands':len(by),'observed':True,'weights12':ww[0],'weights12Ext0':ww[1],'weights12Ext2':ww[2],
        'lowerFraction':sum(ww[0][:6]),'lowerExt0':sum(ww[1][:6]),'lowerExt2':sum(ww[2][:6]),'areaConditional':scalars,
        'lowerPerCell':ll('lower'),'missingPerCell':ll('missingFraction'),'bottomPressurePerCell':ll('pBottom'),
        'closurePerCell':ll('closure'),'lowerSensitivityPerCellLow':ll('lo'),'lowerSensitivityPerCellHigh':ll('hi'),
        'tauReportedPerCell':ll('tau'),'splitCrossedFraction':st.mean(r['result']['splitCrossed'] for r in eligible)}
def compute(archive):
    rs=[];reasons=collections.Counter();quality=collections.Counter();sourceDates={}
    for source,i,h,levels in read(archive):
        out,reason=actual(h,levels);my,season=source['my'],source['season'];lat,lon,node=group(h)
        key=(my,season,lat,lon,node)
        if reason:reasons[reason]+=1
        quality[(int(h['GQUAL']),int(h['P_QUAL']),int(h['DUST_QUAL']))]+=1
        sourceDates[source['date']]={'my':my,'season':season,'startLs':min(source['startLs'],sourceDates.get(source['date'],{}).get('startLs',999)), 'stopLs':max(source['stopLs'],sourceDates.get(source['date'],{}).get('stopLs',-1))}
        rs.append({'key':key,'lat':h['PROFILE_LAT'],'solarZen':h['SOLAR_ZEN'],'ltst':24*h['LTST'],'GQUAL':h['GQUAL'],'P_QUAL':h['P_QUAL'],'DUST_QUAL':h['DUST_QUAL'],'result':out})
    summary={'schema':'mcs-dust-pressure-fractions-v1','sourceDOI':'10.17189/6khc-s052','archiveSHA256':sha(Path(archive).read_bytes()),
     'method':'MCS 21.6μm extinction integrated dτ/dp over normalized pressure bins bottom-to-top. Same total optical depth later used; dust mass is not inferred. Conditional lower extension homogeneous, independently reported PDS column consistency <=15%; strict cross p/ps=.5, extrapolated fraction<=35%, retrieved pressure error<=25%, GQUAL0, DUST_QUAL0/1, P_QUAL0. No fit.',
     'dates':sourceDates,'nSelected':len(rs),'rejectedReasons':dict(reasons),'qualityCounts':{','.join(map(str,k)):v for k,v in quality.items()},'groups':{},'weightsBySeasonLatNode':[]}
    for my in (32,33):
        yr=[r for r in rs if r['key'][0]==my];summary['groups'][str(my)]={}
        for kind in ('all','conditional','strict'):
            summary['groups'][str(my)][kind]=summarize(yr,kind)
        for season in range(4):
            for node in (0,1):
                for band in range(6):
                    a=[r for r in yr if r['key'][1]==season and r['key'][4]==node and math.floor((r['lat']+90)/30)==band]
                    # Require >=4 occupied 10x30 cells per coarse group and >=2
                    # latitude-bin stripes for a useful conditional estimate.
                    c=summarize(a,'conditional');s=summarize(a,'strict');corr=summarize([r for r in a if r['GQUAL']==6],'all')
                    summary['weightsBySeasonLatNode'].append({'my':my,'season':season,'lsCenter':[45,135,225,315][season],'latMin':-90+band*30,'latMax':-60+band*30,'localClockNode':'afternoon' if node else 'earlyAM','selected':len(a),'conditional':c,'strict':s,'correctedGeometryOnly':corr,
                        'conditionalUsable':c['cells']>=4 and c.get('latDateTimeBands',0)>=2,
                        'strictUsable':s['cells']>=4 and s.get('latDateTimeBands',0)>=2})
    # Explicit cross-year coverage: pairs of supported coarse groups, no interpolation.
    return summary
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,default=Path(__file__).parent/'mcs-slices.tar.gz');a=p.parse_args()
    print(json.dumps(compute(a.archive),indent=2,allow_nan=False))
