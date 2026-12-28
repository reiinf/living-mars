#!/usr/bin/env python3
"""Independent comma-column decoding of the pinned MCS DDR PDS products. FMT names establish column indices, not agent's byte slicer. Recomputes QC and equal-orbit medians; only aggregates emitted."""
import argparse, csv, hashlib, json, math, re, statistics as st
from collections import Counter, defaultdict
from pathlib import Path

def verify(work,record):
    z=json.loads(record.read_text());fmt=(work/'DDR1.FMT').read_text();f={}
    for match in re.finditer(r'OBJECT\s*= COLUMN\s*\n(.*?)END_OBJECT\s*= COLUMN',fmt,re.S):
        x=match[1];f[re.search('NAME\\s*=\\s*([^\\n]+)',x)[1].strip()]=int(re.search('COLUMN_NUMBER\\s*=\\s*(\\d+)',x)[1])-1
    names=['1','SCLK','L_S','ORB_NUM','GQUAL','SOLAR_LAT','SOLAR_LON','LTST','PROFILE_LON','SURF_LAT','SURF_LON','T_SURF','T_SURF_ERR','DUST_COLUMN','DUST_COLUMN_ERR','H2OICE_COLUMN','H2OICE_COLUMN_ERR','P_SURF','RQUAL','P_QUAL','T_QUAL','DUST_QUAL','H2OICE_QUAL','SURF_QUAL','OBS_QUAL']
    assert all(n in f for n in names)
    count=Counter();seen=set();groups=defaultdict(lambda:defaultdict(list));source_delta=0
    for s in z['files']:
        raw=(work/(s['id']+'.TAB')).read_bytes();label=(work/(s['id']+'.LBL')).read_bytes();assert hashlib.sha256(raw).hexdigest()==s['sha256'] and hashlib.sha256(label).hexdigest()==s['labelSha256']
        L=label.decode('ascii');assert 'MRO-M-MCS-5-DDR-V6.2' in L
        n=int(re.search(r'FILE_RECORDS\s*=\s*(\d+)',L)[1]);off=int(re.search(r'\^TABLE\s*=\s*\("[^\"]+",\s*(\d+)<BYTES>',L)[1]);sz=int(re.search(r'RECORD_BYTES\s*=\s*(\d+)',L)[1]);assert n==s['records'] and off==s['offset'] and sz==s['recordBytes'] and len(raw)==off-1+n*sz
        lines=raw[off-1:].splitlines(keepends=True);assert len(lines)==n*106;count['records']+=n;count['files']+=1
        for j in range(0,len(lines),106):
            # Profile consists of one surface record + 105 repeated 161-byte level records.
            line=lines[j];assert len(line)==1049 and sum(map(len,lines[j:j+106]))==sz
            # Decimal tokens in the first 47 CSV columns, independently from FMT byte offsets.
            # Skip unneeded long profile vector (all retrieval fields above are before column 48).
            row=next(csv.reader([line.decode('ascii')[:1050]],skipinitialspace=True))
            v=lambda x:float(row[f[x]])
            lat=v('SURF_LAT');lon=v('SURF_LON')
            if not -60<=lat<-50:continue
            count['geo']+=1
            R={k:v(k) for k in names}
            count['geoSurfQual'+str(int(R['SURF_QUAL']))]+=1
            # Keep source QC semantics explicit; not reading prior or model values.
            if not all(math.isfinite(x) for x in R.values()):continue
            if R['1']!=0 or R['GQUAL']!=0 or R['RQUAL']!=0 or R['T_QUAL'] not in {0,1} or R['SURF_QUAL'] not in {0,1,2,3} or R['OBS_QUAL'] not in {0,7,10,17}:continue
            if not (0<R['T_SURF_ERR']<=2 and 100<R['T_SURF']<360 and 0<=R['L_S']<360 and -180<=lon<=360 and -180<=R['SOLAR_LON']<=360 and -26<=R['SOLAR_LAT']<=26 and 0<=R['LTST']<=1):continue
            count['surfaceQC']+=1
            pl=(12+(R['PROFILE_LON']-R['SOLAR_LON'])/15)%24
            err=abs(math.remainder(pl-24*R['LTST'],24))
            if err>.001:count['profileTimeFail']+=1;continue
            count['profileTimePass']+=1
            lt=(12+(lon-R['SOLAR_LON'])/15)%24
            phase='day' if math.sin(math.radians(lat))*math.sin(math.radians(R['SOLAR_LAT']))+math.cos(math.radians(lat))*math.cos(math.radians(R['SOLAR_LAT']))*math.cos(math.radians(15*(lt-12)))>0 else 'night'
            view='nadir' if R['SURF_QUAL']<=1 else 'oblique';count[view+'SurfaceQC']+=1
            if R['DUST_QUAL'] not in {0,1,2,3} or R['H2OICE_QUAL'] not in {0,1}:continue
            vals=[R[n] for n in ('DUST_COLUMN','DUST_COLUMN_ERR','H2OICE_COLUMN','H2OICE_COLUMN_ERR')]
            if min(vals)<0 or vals[0]+vals[1]>.12 or vals[2]+vals[3]>.08:continue
            count['clearQC']+=1;count[view+'ClearQC']+=1
            warm=R['L_S']>=240 and R['T_SURF']>165
            if warm:count['warm']+=1;count[view+'Warm']+=1
            if R['SCLK'] in seen:count['duplicate']+=1;continue
            seen.add(R['SCLK']);sec=(0 if lat>=-55 else 12)+math.floor((lon%360)/30);b=math.floor(R['L_S']/10)*10;h=math.floor(lt+.5)%24;R.update({'lt':lt,'lonE':lon%360,'date':s['id'][:8]})
            for k in ['allqc','warm'] if warm else ['allqc']:
                groups[(sec,b,h,phase,view,k)][R['ORB_NUM']].append(R)
    for k in set(count)|set(z['counts']):assert count[k]==z['counts'].get(k,0),(k,count[k],z['counts'].get(k,0))
    table={(r['sector'],r['lsBin'],r['hour'],r['phase'],r['view'],r['selection']):r for r in z['rows']};assert table.keys()==groups.keys();maxdiff=0.;supported=Counter()
    for key,orbits in groups.items():
        row=table[key];allrows=[r for rr in orbits.values() for r in rr];temps=sorted(st.median(a['T_SURF'] for a in v) for v in orbits.values())
        med=st.median(temps);assert len(allrows)==row['n'] and len(orbits)==row['nPass'] and len(set(a['date'] for a in allrows))==row['nDates']
        epmean=lambda n:st.mean(st.mean(a[n] for a in v) for v in orbits.values())
        cmp={'T':med,'TMean':epmean('T_SURF'),'TMin':min(a['T_SURF'] for a in allrows),'TMax':max(a['T_SURF'] for a in allrows),'LsMean':epmean('L_S'),'latMean':epmean('SURF_LAT'),'TErrMean':epmean('T_SURF_ERR'),'dustMean':epmean('DUST_COLUMN'),'dustErrMean':epmean('DUST_COLUMN_ERR'),'iceMean':epmean('H2OICE_COLUMN'),'iceErrMean':epmean('H2OICE_COLUMN_ERR')}
        wrap=lambda a,k,p:k+math.remainder(a-k,p)
        cm=lambda n,k,p:st.mean(st.mean(wrap(a[n],k,p) for a in v) for v in orbits.values())%p
        cmp['LTMean']=cm('lt',key[2],24);cmp['lonMean']=cm('lonE',(key[0]%12)*30+15,360)
        for k,v in cmp.items():
            d=abs(v-row[k]);maxdiff=max(maxdiff,d);assert d<5.1e-8,(key,k,d)
        if len(orbits)>=2:supported[key[4]+'_'+key[5]]+=1
    for k,v in z['support'].items():assert supported[k]==v['supported']
    return {'sourceRecordSHA':hashlib.sha256(record.read_bytes()).hexdigest(),'year':z['my'],'completePackets':len(z['files']),'plannedPackets':z['plannedFiles'],'missingPackets':len(z['missing']),'records':count['records'],'uniqueQualifiedFootprints':len(seen),'rows':len(table),'supported':dict(supported),'maxSummaryDifference':maxdiff,'labelNamesAndHashVerified':True}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('work',type=Path);p.add_argument('record',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(verify(a.work,a.record),indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':main()
