#!/usr/bin/env python3
"""Independent matched-support temperature/uncertainty audit. No CO2 mass fields loaded."""
from collections import defaultdict
from pathlib import Path
import argparse, gzip, hashlib, json, math, statistics as st

H=Path(__file__).resolve().parent
EPOCH='91337681219bddf02c92e4769820753b45eaf316'
EPS=(1., .95, .90)  # fixed, not inferred; .90 additional stress outside primary .95–1
C2=1.438776877  # K cm; second radiation constant

def bt(ts,eps,source):
    """Equivalent blackbody temperature of an unresolved isothermal gray surface.
    For MCS, monochromatic approximation at channel B1 center 316 cm^-1;
    for TES bolometer, broad gray bolometric approximation. Neither a full
    instrument response nor atmospheric correction; actual source operator matters."""
    if not (math.isfinite(ts) and 80 < ts < 370 and 0<eps<=1): raise ValueError('invalid brightness argument')
    if source=='MCS':
        a=C2*316.; return a/math.log1p(math.expm1(a/ts)/eps)
    if source=='TES': return ts*eps**.25
    raise ValueError(f'unknown instrument {source}')

def rmse(x): return math.sqrt(st.mean(a*a for a in x)) if x else None

def metrics(x):
    if not x:return None
    return {'n':len(x),'biasK':st.mean(x),'maeK':st.mean(abs(a) for a in x),'rmseK':rmse(x)}

def groupmatch(rows,cases,predict):
    """Strict complete-case common support. Row keys are defined by observation source.
    Phase is observation LTST; no candidate-dependent deletion. A missing primary
    row is disclosed and all candidates rejected for that row, never filled.
    """
    seen=set();matched=[];missing=[]
    for row in rows:
        k=row['id']; assert k not in seen; seen.add(k)
        values={case:predict(k,case) for case in cases}
        if any(v is None or not isinstance(v,(float,int)) or not math.isfinite(v) for v in values.values()):
            missing.append(k);continue
        assert all(80<v<370 for v in values.values())
        matched.append((row,values))
    return matched,missing

def block(r, width=30):
    h=r['LtMean']%24
    # Opposite halves centered around local noon/midnight; twilight may be
    # imbalanced by sample and can be separately diagnosed in original row.
    phase=r.get('phase','day' if 6<=h<18 else 'night')
    return (r['sensor'],r['my'],int(r['LsMean']//width)*width,r['lat0'],phase)

def compact_key(b):return '|'.join(map(str,b))

def b_metrics(x,width):
    g=defaultdict(list)
    for r,e in x:g[block(r,width)].append(e)
    by={compact_key(k):metrics(v) for k,v in sorted(g.items())}
    # RMS of block RMSE values gives equal mass to blocks despite sparse counts;
    # supplement with average block MAE/bias and all-row summaries.
    return {'nRows':len(x),'nBlocks':len(g),'biasK':st.mean(v['biasK'] for v in by.values()) if by else None,
            'maeK':st.mean(v['maeK'] for v in by.values()) if by else None,
            'rmseK':rmse([v['rmseK'] for v in by.values()]),'groups':by}

def score(rows,cases,predict,controls):
    matched,missing=groupmatch(rows,cases,predict)
    result={'primaryDefinition':'observed temperatures >165 K in Ls240–360°, and upstream instrument QC; matched common support; TES reuse; MCS withheld', 'nInput':len(rows),'nMatched':len(matched),'missing':missing,'parts':{}}
    periods=sorted({(r['sensor'],r['my']) for r,_ in matched},key=lambda p:(p[0]!='TES',p[1]))
    for sensor,year in periods:
        for season in (['all-qc','warm','all-qc-oblique','warm-oblique'] if sensor=='MCS' else ['all-qc','warm']):
            def eligible(r):
                if r['sensor']!=sensor or r['my']!=year:return False
                if sensor=='MCS':
                    if season in ('all-qc-oblique','warm-oblique'):return r.get('selection')==('warm' if season=='warm-oblique' else 'allqc') and r.get('view')=='oblique' and r.get('nPass',0)>=2
                    if r.get('view','nadir')!='nadir' or r.get('nPass',2)<2:return False
                    if 'selection' in r and r['selection'] != ('warm' if season=='warm' else 'allqc'):return False
                return season!='warm' or (r.get('primary',True) and 240<=r['LsMean']<360 and r['TbK']>165)
            part=[(r,p) for r,p in matched if eligible(r)]
            if not part:continue
            groups=defaultdict(int)
            for r,p in part:groups[compact_key(block(r))]+=1
            S={'nMatched':len(part),'blockCounts':dict(sorted(groups.items())),'cases':{}}
            for ep in EPS:
                x={c:[(r,bt(p[c],ep,sensor)-r['TbK']) for r,p in part] for c in cases}
                rec={c:{'all':metrics([e for _,e in es]),'balanced30':b_metrics(es,30),'balanced90':b_metrics(es,90)} for c,es in x.items()}
                # Paired leave-one Ls block out. Equal phase/belt/sensor-year block weighting.
                all_ls=sorted({block(r)[2] for r,_ in part})
                for c,es in x.items():
                    rec[c]['leaveOneLs30']={str(ls):b_metrics([(r,e) for r,e in es if block(r)[2]!=ls],30)['rmseK'] for ls in all_ls}
                    rec[c]['pairedBaselineByBlock']={}
                    for ctrl in controls:
                        if ctrl not in x:continue
                        g=rec[c]['balanced30']['groups']; h=rec[ctrl]['balanced30']['groups']; assert g.keys()==h.keys()
                        d=[h[k]['rmseK']-v['rmseK'] for k,v in g.items()]
                        rec[c]['pairedBaselineByBlock'][ctrl]={'n':len(d),'minGainK':min(d),'medianGainK':st.median(d),'maxGainK':max(d),'positive':sum(a>0 for a in d)}
                S['cases'][str(ep)]=rec
            for c in cases:
                primary=S['cases']['1.0'][c]['balanced30']['rmseK']
                alternative=S['cases']['0.95'][c]['balanced30']['rmseK']
                # Lower bound and operator sensitivity are explicit no-claim guard,
                # not confidence/noise distribution and not a fitted offset.
                S.setdefault('indifferenceFloorLowerBoundK',{})[c]=max(2,abs(primary-alternative))
            S['rankingAtUnitEmissivity']=sorted([c for c in cases if c!='PQ19Conditional'],key=lambda c:S['cases']['1.0'][c]['balanced90' if sensor=='TES' else 'balanced30']['rmseK'])
            result['parts'][sensor+str(year)+'-'+season]=S
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('matched',type=Path);p.add_argument('out',type=Path);p.add_argument('--control',action='append',default=['Q17Cmean','MeanHomogeneousI','HomogeneousI']);args=p.parse_args()
    raw=args.matched.read_bytes();data=json.loads(gzip.decompress(raw) if raw[:2]==b'\x1f\x8b' else raw)
    assert len(data['cases'])==len(set(data['cases']))
    out=score(data['rows'],data['cases'],lambda i,c:data['predictions'][i].get(c),args.control)
    out['matchedSHA256']=hashlib.sha256(raw).hexdigest();out['sourceEpoch']=EPOCH
    raw=(json.dumps(out,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode()
    args.out.write_bytes(gzip.compress(raw,compresslevel=9,mtime=0) if args.out.suffix=='.gz' else raw)
if __name__=='__main__':main()
