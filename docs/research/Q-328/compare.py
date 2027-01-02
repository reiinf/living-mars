#!/usr/bin/env python3
"""Frozen model-vs-positive-only CRISM support, Q328. No model run/network.
Model-zero windows are observed archive endpoints with enclosing nodes, not a proof of
hourly physical absence or equivalence of map probability to mass."""
from pathlib import Path
import argparse, hashlib, io, json
from itertools import combinations
import numpy as np
Q=Path(__file__).parent
def sha(x):return hashlib.sha256(x).hexdigest()
def pinned(path,want):
    b=path.read_bytes()
    if sha(b)!=want:raise ValueError(f'wrong input bytes: {path}')
    return b
def jj(path,want):return json.loads(pinned(path,want))
def model(root):
    q=root/'docs/research/Q-75';m=jj(q/'nominal-series-manifest.json','2c6cffd50c00ec0809b67087d864fd00bb053b6f5bd8a8abcd7e61b5acc6f6cc')
    streams={k:[] for k in m['arrays']}
    for part in m['chunks']:
        with np.load(io.BytesIO(pinned(q/part['name'],part['sha'])),allow_pickle=False) as d:
            for k,v in streams.items():v.append(d[k])
    a={k:np.concatenate(v) for k,v in streams.items()}
    for k,v in a.items():
        spec=m['arrays'][k]
        assert list(v.shape)==spec['shape'] and sha(v.tobytes())==spec['sha']
    ls=a['Ls'];y=a['columns'];ice=y[:,73:109]
    assert len(ls)==1374 and np.all(np.diff(ls)>0) and np.array_equal(ls,y[:,0]) and np.isfinite(ice).all() and (ice>=0).all()
    return ls,ice

def ring_index(lat0):
    assert -90<=lat0<=85 and lat0%5==0
    return (lat0+90)//5
def nodes(ls,a,b):
    # Three contiguous copies also support a wrap over 0°/360°; exact boundary included.
    assert -360<a<=b<720 and b-a<360
    lx=np.r_[ls-360,ls,ls+360]
    i=np.searchsorted(lx,a,side='right')-1;j=np.searchsorted(lx,b,side='left')
    assert i>=0 and j<len(lx)
    ids=np.arange(i,j+1);return lx[ids],ids%len(ls)
def window(ls,ice,bands,a,b):
    dates,ids=nodes(ls,a,b);m=ice[np.ix_(ids,bands)];n=len(ls)
    peaks=[float(ls[np.argmax(ice[:,k])]) for k in bands]
    return dict(nNodes=len(ids),firstLs=float(dates[0]),lastLs=float(dates[-1]),minKgM2=float(m.min()),maxKgM2=float(m.max()),
                allExactZero=bool(np.all(m==0)),postPeak=bool(a>=max(peaks) and b<360),zeroAfterPeak=bool(np.all(m==0) and a>=max(peaks) and b<360))
def episodes(ls,x):
    inds=np.flatnonzero(x!=0);peak=int(np.argmax(x))
    zeros=(x==0);start=np.flatnonzero(zeros&~np.r_[False,zeros[:-1]]);end=np.flatnonzero(zeros&~np.r_[zeros[1:],False])
    res=[]
    for a,b in zip(start,end):
        res.append(dict(firstZeroLs=float(ls[a]),lastZeroLs=float(ls[b]),previousPositiveLs=float(ls[a-1]) if a else None,nextPositiveLs=float(ls[b+1]) if b+1<len(ls) else None,afterPeak=bool(a>peak)))
    return res
def validate(rows,seasons):
    expected={(latitude,s,e) for latitude in (-60,-55) for s in seasons for e in range(0,360,30)}
    result={}
    for o in rows:
        key=(o['lat0'],o['Ls0'],o['lon0E'])
        assert key in expected and key not in result and o['lat1']==key[0]+5 and o['Ls1']==key[1]+10 and o['lon1E']==key[2]+30 and o['localHour']==15
        assert o['nPossibleSubcells']==150 and 0<=o['nSubcells']<=150 and 0<=o['nValid']<=o['nSampled'] and 0<=o['supportFraction']<=1
        assert (o['nValid']==0)==(o['pMean'] is None)
        assert o['pMean'] is None or 0<=o['pMean']<=1
        result[key]=o
    assert set(result)==expected
    return result
def strong(o):
    return o is not None and o['pMean'] is not None and o['pMean']>=.5 and o['nSubcells']>=30 and o['supportFraction']>=.05
def observed(o):return o is not None and o['pMean'] is not None
def slim(o):return {k:o[k] for k in ['nSubcells','nValid','supportFraction','pMean']} if o else None
def aggregate(ls,ice,coarse,native):
    pairs=[];hits=[];positive_after_zero=[];summary=[];data={}
    for lat in (-60,-55):
        band=ring_index(lat)
        for k in range(150,260,10):
            # full 10 degree bin widened by 5 degrees and bounded by archive nodes
            w0=window(ls,ice,[band],k,k+10);w5=window(ls,ice,[band],k-5,k+15)
            dd={'latitude':[lat,lat+5],'Ls':[k,k+10],'nominal':w0,'expanded':w5,'nObservedSectors':0,'nStrongSectors':0,'nStrongZeroNominal':0,'nStrongZeroExpanded':0,'nDualNativeStrongZeroExpanded':0,'positiveSectorsAfterExpandedZero':0}
            for lon in range(0,360,30):
                key=lat,k,lon; c=coarse[key];n=native.get(key);s=strong(c);nStrong=strong(n)
                dd['nObservedSectors']+=int(observed(c));dd['nStrongSectors']+=int(s)
                h=s and w5['zeroAfterPeak'];dd['nStrongZeroNominal']+=int(s and w0['zeroAfterPeak']);dd['nStrongZeroExpanded']+=int(h);dd['nDualNativeStrongZeroExpanded']+=int(h and nStrong)
                if observed(c) and c['pMean']>0 and w5['zeroAfterPeak']:
                    dd['positiveSectorsAfterExpandedZero']+=1
                    positive_after_zero.append({'key':key,'coarse':slim(c),'native':slim(n),'strong':bool(h)})
                data[key]=bool(h)
                if h:hits.append(dict(key=key,coarse=slim(c),native=slim(n),strongAtBothResolutions=bool(nStrong)))
            longitudes=[key[2] for key,ok in data.items() if key[:2]==(lat,k) and ok]
            dd['expandedZeroStrongLongitudes']=longitudes
            dd['hasSeparatedSectorsAtLeast60deg']=any(abs((a-b+180)%360-180)>=60 for a,b in combinations(longitudes,2))
            summary.append(dd)
    for (lat,k,lon),h in data.items():
        if h and data.get((lat,k+10,lon),False):
            n1=strong(native.get((lat,k,lon)));n2=strong(native.get((lat,k+10,lon)))
            pairs.append({'latitude':lat,'longitudeE':lon,'consecutiveBins':[k,k+10],'bothBinsNativeStrong':bool(n1 and n2)})
    return dict(summary=summary,strongExpandedZeroSectors=hits,positiveButPossiblyWeakExpandedZeroSectors=positive_after_zero,consecutiveSameSectorPairs=pairs,
                interpretation="Merged MY/Ls map and no raw passes: aggregate repeat cannot establish local recurrence.")
def spectrum(ls,ice,sites,q30):
    ref={o['name']:o for o in q30['sites']};ans=[]
    for s in sites['sites']:
        o=ref[s['name']];assert s['lat']==o['lat'] and s['lonE']==o['lon']
        # Latitude uncertainty convention inclusive; crossing a band edge counts both possible rings.
        b=[k for k in range(18) if -90+5*k<=s['lat']+.5 and -85+5*k>=s['lat']-.5]
        rec=[]
        for p in s['points']:
            x=p['Ls'];rec.append({**p,'nominal':window(ls,ice,b,x,x),'expanded':window(ls,ice,b,x-5,x+5)})
        bad=[r['Ls'] for r in rec if r['expanded']['zeroAfterPeak']]
        repeat=any(abs(a-b)>=10 for a,b in combinations(bad,2))
        ans.append(dict(site=s['name'],latitude=s['lat'],possibleBandRanges=[[-90+5*k,-85+5*k] for k in b],points=rec,expandedConflictingDates=bad,repeatedExpandedConflictWithinSite=repeat,context=s['context']))
    return ans
def moments(ls,ice):
    w=np.diff(np.sin(np.deg2rad(np.arange(-90,91,5))))/2;A=4*np.pi*3389500**2;out=[]
    for lo,hi,dates,obs,mode in [(-60,-50,[135,145],[171,164],'regional mean kg/m²'),(-90,-50,[160],[6.6],'mass E15 kg'),(-90,-60,[166],[6.1],'mass E15 kg')]:
        jj=np.arange(ring_index(lo),ring_index(hi));z=ice[:,jj]@w[jj];z=z/w[jj].sum() if hi-lo==10 else z*A/1e15
        peak=int(np.argmax(z));entries=[]
        for theta,ob in zip(dates,obs):
            k=int(np.argmin(abs(ls-theta)));dist=np.abs((np.arange(len(ls))-k+len(ls)//2)%len(ls)-len(ls)//2);win=dist<10*1374/686.98
            entries.append(dict(Ls=theta,observed=ob,modelAtPhase=float(np.interp(theta,ls,z)),modelMean20EarthDays=float(z[win].mean()),ringMinInWindowKgM2=np.min(ice[np.ix_(np.flatnonzero(win),jj)],axis=0).tolist(),
                                ringCount=len(jj),ringNeverCondensedAtOrBeforePhase=[int(t) for t in jj if np.all(ice[ls<=theta,t]==0)],peakPriorOrAtPhase=float(z[ls<=theta].max())))
        out.append(dict(region=[lo,hi],quantity=mode,peak=float(z[peak]),peakLs=float(ls[peak]),entries=entries))
    return out
def run(root,modroot):
    proto=sha((Q/'PROTOCOL.md').read_bytes());assert proto=='b819e5796f7d37982a989e786df19cbd4969556347a3b0e73708ea9519754afe'
    dates=jj(Q/'pilorget-positive.json','c693064a6674cd99ade3246c93ba89d7b75f95a34d8b9a91d5807477e824c136')
    q=root/'docs/research/Q-17/observations';cr=jj(q/'crism.json','15e4ba6262d8398b48d25a8b294280b36cd35f213a822e111e492d2cb3a95a14')
    nr=jj(q/'crism-full-native.json','4b2adc5cd47567c8b96fcd60e45d6f6b2bd32a78454c510767b53063f209e984');q30=jj(root/'docs/research/Q-30/polar/observations.json','bbeff9b3d98af0d11d59058ee083e986047642db55c7d175a9dc61e3252be358')
    assert cr['rasterPPD']==8 and nr['nativePPD']==64 and nr['seasons']==[20,80,140,200]
    a=validate(cr['rows'],range(0,360,10));b=validate(nr['rows'],nr['seasons']);ls,ice=model(modroot)
    summary=[]
    for k in range(8):
        x=ice[:,k];summary.append(dict(lat=[-90+k*5,-85+k*5],peakLs=float(ls[x.argmax()]),peakKgM2=float(max(x)),exactZeroEpisodes=episodes(ls,x)))
    return dict(protocolSha256=proto,sourceBase='797529f6cbc4d7d9f4cdabef255ee81e2ee5452a',model='unchanged Q75A final year 1374 archived nodes',
        southPolarRings=summary,CRISM=aggregate(ls,ice,a,b),PilorgetMY28=spectrum(ls,ice,dates,q30),HENDTiming=moments(ls,ice))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('repository',type=Path);p.add_argument('--model-root',type=Path);a=p.parse_args()
    print(json.dumps(run(a.repository,a.model_root or a.repository),ensure_ascii=False,indent=2,allow_nan=False))
