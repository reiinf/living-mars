#!/usr/bin/env python3
"""Observation-only frost/diurnal support diagnostics; does NOT fit or declare a phase."""
import argparse,json,math,statistics as st,hashlib,gzip
from collections import defaultdict,Counter
from pathlib import Path
from identifiability import sat_ice

def load(p):
 raw=p.read_bytes();return json.loads(gzip.decompress(raw) if raw[:2]==b'\x1f\x8b' else raw)
def sat(T):return sat_ice(T) if T is not None and 110<T<=273.16 else None

def build(paths):
 rows=sum([load(p)['rows']for p in paths],[]);sets=defaultdict(list)
 for r in rows:
    if not r['humidityValid']:continue
    kind='Phoenix' if r['site']=='Phoenix' else 'Jezero dry' if r['sol']<200 else 'Jezero wet' if r['sol']<320 else 'Jezero reserve';sets[(kind,r['split'])].append(r)
 output={}
 for k,rr in sorted(sets.items()):
    groups=defaultdict(list);count=Counter();obsP=[];vmr=[];logerr=[]
    def err(r,author=False):
        x=r.get('pH2OErrorPa');return x if isinstance(x,(int,float)) and x>0 else r.get('authorPH2OErrorPa') if author else None
    for r in rr:
        count['humidity']+=1;obsP.append(r['pH2OPa']);groups[r['sol']].append(r)
        if r['vmrPpm'] is not None:vmr.append(r['vmrPpm'])
        e=err(r);ae=err(r,True)
        if ae is not None and 0<ae<r['pH2OPa']:logerr.append(math.log1p(ae/r['pH2OPa']))
        if r.get('airForcingValid'):count['air']+=1
        if not r.get('forcingValid') or r['tSurfaceK'] is None:continue
        count['surfaceBrightnessProxy']+=1;count['strictSurface']+=bool(r.get('forcingStrict'))
        s=sat(r['tSurfaceK']);p=r['pH2OPa'];u=r.get('tSurfaceErrorK')
        if s is None:continue
        if p<s:count['nominalBelowIceSatAtBrightness']+=1
        else:count['nominalAtOrAboveIceSatAtBrightness']+=1
        for f,d in [('sourceOnly',e),('authorSameSensorSensitivity',ae)]:
            if d is None or u is None:continue
            for pad in [0,2,5]:
                low=sat(r['tSurfaceK']-u-pad);high=sat(r['tSurfaceK']+u+pad)
                if low is not None and p+d<low:count[f+'_robustBelow'+str(pad)+'K']+=1
                elif high is not None and max(0,p-d)>=high:count[f+'_robustAbove'+str(pad)+'K']+=1
                else:count[f+'_indeterminate'+str(pad)+'K']+=1
    windows={}
    for tag,a0,a1,b0,b1,sign in [('evening',18,21,21,24,-1),('dawn',0,6,6,9,1)]:
        q=[];strict=0;conditional_ground=0
        for sol,r in sorted(groups.items()):
            a=[v for v in r if a0<=v['ltstHour']<a1];b=[v for v in r if b0<=v['ltstHour']<b1]
            if min(len(a),len(b))<2:continue
            # No interpolation and no implied identifiability: pressure change between available windows.
            d=st.median(v['pH2OPa']for v in b)-st.median(v['pH2OPa']for v in a)
            both=a+b;ground=all(v.get('forcingValid') and v.get('tSurfaceK') is not None for v in both);cond=ground and all((sat(v['tSurfaceK']) or 0)>v['pH2OPa'] for v in both)
            conditional_ground+=cond; strict+=cond and all(v.get('forcingStrict')and err(v) is not None for v in both)
            q.append({'sol':sol,'nFirst':len(a),'nSecond':len(b),'deltaMedianPa':d,'signMatches':d*sign>0,'nominalSubsatBrightnessProxy':cond})
        windows[tag]={'eligibleSols':len(q),'signMatches':sum(z['signMatches']for z in q),'conditionalNominalBelowSat':conditional_ground,'strictGroundAndError':strict,'rows':q}
    output['|'.join(k)]={'counts':dict(count),'medianObservedPa':st.median(obsP),'medianObservedVmrPpm':st.median(vmr) if vmr else None,'medianLogSourceOrSameSensorAuthorError':st.median(logerr) if logerr else None,'windows':windows}
 return {'sources':{p.name:hashlib.sha256(p.read_bytes()).hexdigest()for p in paths},'groups':output,'interpretation':'Sun phase and clock windows differ; conditional broadband/spectral ground brightness and same-sensor author uncertainty stress is not calibrated kinetic ground or frost detection. Below saturation does not uniquely identify adsorption versus transport. Missing data not zeros. No strict result from author uncertainty.'}
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('out',type=Path);p.add_argument('paths',nargs='+',type=Path);a=p.parse_args();a.out.write_text(json.dumps(build(a.paths),indent=2,sort_keys=True,allow_nan=False)+'\n')
