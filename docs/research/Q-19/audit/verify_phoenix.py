#!/usr/bin/env python3
"""Independent XML-labelled CSV verification of Phoenix recalibrated TECP values and 20-minute bins."""
import argparse,csv,hashlib,json,math,statistics as st,xml.etree.ElementTree as ET
from collections import Counter,defaultdict
from pathlib import Path
from identifiability import sat_ice
DEV=set(range(50,60))|set(range(70,80))|set(range(100,110));HOLD=set(range(60,70))|set(range(80,90))|set(range(110,120))

def sha(raw):return hashlib.sha256(raw).hexdigest()
def read(path,label):
    root=ET.fromstring(label.read_bytes());meta={}
    for node in root.findall('.//{*}Field_Delimited'):
        name=node.findtext('{*}name');n=int(node.findtext('{*}field_number'))-1;meta[name]={'index':n,'unit':node.findtext('{*}unit')}
    def ix(k):return meta[k]['index']
    assert meta['Water Vapor Pressure']['unit']=='Pa' and meta['Board Temperature']['unit']=='K' and meta['Frost Point Temperature']['unit']=='K' and meta['Relative Humidity at TECP Board']['unit']=='percent' and meta['Volume Mixing Ratio']['unit']=='ppm'
    rows=[]
    for raw in csv.reader(path.open(newline='')):
        assert len(raw)==8;v=list(map(float,raw));assert all(map(math.isfinite,v));sol=int(v[ix('Sol Number')]);lt=v[ix('LTST')];tb=v[ix('Board Temperature')];tf=v[ix('Frost Point Temperature')];p=v[ix('Water Vapor Pressure')];e=v[ix('Uncertainty in Water Vapor Pressure')];rh=v[ix('Relative Humidity at TECP Board')];x=v[ix('Volume Mixing Ratio')];assert 0<=lt<24 and p>0 and e>0 and rh>=0 and 180<=tb<=263 and 170<=tf<=220
        vmr=x if x!=-999999 else None
        assert vmr is None or vmr>0
        rows.append((sol,lt,tb,tf,p,e,rh,vmr))
    assert len(rows)==int(root.findtext('.//{*}Table_Delimited/{*}records'))
    return rows,meta

def describe(rows):
    count=Counter();bins=defaultdict(list);pErr=[];rhErr=[];errorFrac=[];P=[]
    for sol,lt,tb,tf,p,e,rh,vmr in rows:
        split='development' if sol in DEV else ('holdout' if sol in HOLD else 'outside')
        count[split]+=1;count['missingVMR']+=vmr is None;pErr.append(sat_ice(tf)/p-1);rhErr.append(100*p/sat_ice(tb)/rh-1 if rh>0 else None);errorFrac.append(e/p)
        if vmr is not None:P.append(1e6*p/vmr)
        if split!='outside':bins[(sol,math.floor(3*lt))].append((lt,tb,tf,p,e,rh,vmr))
    bcount=Counter();sols=defaultdict(set)
    for (sol,k),v in bins.items():
        split='development' if sol in DEV else 'holdout';bcount[split]+=1;sols[split].add(sol)
        if any(16<=x[0]<22 for x in v):bcount[split+'Evening']+=1
        if any(4<=x[0]<9 for x in v):bcount[split+'Morning']+=1
    return {'records':len(rows),'splitRawCounts':dict(count),'splitBins20MinCounts':dict(bcount),'splitSolCounts':{k:len(v) for k,v in sols.items()},'pFromIndependentFrostPointFormulaRelDifference':{'maxAbs':max(map(abs,pErr)),'median':st.median(pErr)},'rhFromIndependentBoardFormulaRelDifference':{'maxAbs':max(abs(x) for x in rhErr if x is not None),'median':st.median(x for x in rhErr if x is not None)},'sourceVaporPressureRelativeUncertainty':[min(errorFrac),max(errorFrac)],'totalPressureImpliedFromAuthorVMRPa':[min(P),st.median(P),max(P)],'warning':'Pressure and RH, frostpoint and VMR are linked by the published calibration/inversion; consistency does not verify four independent observations. Author P implied from p/VMR is not independent raw barometer. Board T not ambient/ground T.'}

def check(path,label,fixture=None):
    rows,fields=read(path,label);result=describe(rows);result.update(sourceSHA256=sha(path.read_bytes()),labelSHA256=sha(label.read_bytes()),fieldSemantics=fields)
    if fixture:
        records=json.loads(fixture.read_bytes())['rows'];raw=defaultdict(list)
        for sol,lt,tb,tf,p,e,rh,vmr in rows:
            if sol in DEV or sol in HOLD:raw[(sol,math.floor(3*lt))].append([lt,tb,tf,p,e,rh,vmr])
        assert len(records)==len(raw);seen=set();err=0.
        fields=['tSensorK','frostPointK','pH2OPa','pH2OErrorPa','rhIcePctSensor','vmrPpm']
        for z in records:
            k=(z['sol'],math.floor(3*z['ltstHour'])); assert k not in seen;seen.add(k);src=raw[k]
            assert z['split']==('development' if z['sol'] in DEV else 'holdout')
            assert z['tAirK'] is None and z['tSurfaceK'] is None and z['pPa'] is None and not z['forcingValid']
            for i,f in enumerate(fields,1):
                vals=[x[i] for x in src if x[i] is not None];assert len(vals)==z['n'].get(f,0)
                if not vals:assert z[f] is None;continue
                err=max(err,abs(z[f]-st.median(vals)));assert abs(z[f]-st.median(vals))<=5.1e-8,(k,f,z[f],st.median(vals))
                assert abs(z['support'][f]['min']-min(vals))<=5.1e-8 and abs(z['support'][f]['max']-max(vals))<=5.1e-8
            assert abs(z['elapsedSec']-(z['sol']+z['ltstHour']/24)*88775.244)<.001
        result['fixtureSHA256']=sha(fixture.read_bytes());result['verifiedGroupedRows']=len(seen);result['maxGroupedMedianDelta']=err
    return result
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('csv',type=Path);p.add_argument('xml',type=Path);p.add_argument('out',type=Path);p.add_argument('--fixture',type=Path);a=p.parse_args();a.out.write_text(json.dumps(check(a.csv,a.xml,a.fixture),indent=2,sort_keys=True,allow_nan=False)+'\n')
