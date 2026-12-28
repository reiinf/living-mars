"""Deterministic PDS DDR1 fixed-column reading; aggregate only selected data.
No raw tables are included in output."""
import datetime as dt,collections,math,sys,json,hashlib,statistics as st,pathlib,re
from fetch import ROOT,WORK,PRIMARY,DIAGNOSTIC,HOURS,url,label
FIELDS={'quality':(1,1),'clock':(34,15),'Ls':(50,10),'orbit':(76,8),'gqual':(85,6),'solarLat':(92,10),'solarLon':(103,10),'profileLT':(126,9),'profileLon':(149,12),'lat':(210,10),'lon':(221,11),'T':(244,9),'TErr':(254,11),'dust':(296,12),'dustErr':(309,16),'ice':(362,15),'iceErr':(378,19),'P':(434,9),'PErr':(444,13),'rqual':(492,6),'pqual':(499,7),'tqual':(507,7),'dqual':(515,10),'iqual':(540,13),'squal':(568,10),'oqual':(579,10)}
def field(row,name):
    start,n=FIELDS[name];return float(row[start-1:start-1+n])
def lt(lon,solar):return (12+(lon-solar)/15)%24
def angle(a,b):return abs((a-b+180)%360-180)
def solarcos(lat,slat,soltime):
    x,y,z=map(math.radians,(lat,slat,15*(soltime-12)))
    return math.sin(x)*math.sin(y)+math.cos(x)*math.cos(y)*math.cos(z)
def sector(lat,lon): return (0 if lat>=-55 else 12)+int((lon%360)//30)
def valid(a):
    return all(map(math.isfinite,a.values()))

def row_metrics(raw,count):
    lat=field(raw,'lat')
    if not -60<=lat<-50:return
    count['geo']+=1
    a={k:field(raw,k) for k in FIELDS}
    # Diagnostic geometry flags before other filters, demonstrating lack of actual nadir coverage.
    count['geoSurfQual'+str(int(a['squal']))]+=1
    if not(valid(a) and a['quality']==0 and a['gqual']==0 and a['rqual']==0 and a['tqual'] in (0,1) and a['squal'] in (0,1,2,3) and a['oqual'] in (0,7,10,17) and 0<a['TErr']<=2 and 100<a['T']<360 and 0<=a['Ls']<360 and -180<=a['lon']<=360 and -180<=a['solarLon']<=360 and -26<=a['solarLat']<=26 and 0<=a['profileLT']<=1):return
    count['surfaceQC']+=1
    # Verify longitude sign and time for instrument center before using its true surface footprint.
    error=angle((lt(a['profileLon'],a['solarLon'])*15),(a['profileLT']*360))/15
    if error>0.001: count['profileTimeFail']+=1;return
    count['profileTimePass']+=1
    a['lt']=lt(a['lon'],a['solarLon']);a['lon']%=360
    a['hour']=int(math.floor(a['lt']+0.5))%24
    a['phase']='day' if solarcos(a['lat'],a['solarLat'],a['lt'])>0 else 'night'
    a['view']='nadir' if a['squal'] in (0,1) else 'oblique'
    count[a['view']+'SurfaceQC']+=1
    if not(a['dqual'] in(0,1,2,3) and a['iqual'] in(0,1) and 0<=a['dust'] and 0<=a['dustErr'] and 0<=a['ice'] and 0<=a['iceErr'] and a['dust']+a['dustErr']<=.12 and a['ice']+a['iceErr']<=.08):return
    count['clearQC']+=1;count[a['view']+'ClearQC']+=1
    if a['Ls']>=240 and a['T']>165: count['warm']+=1;count[a['view']+'Warm']+=1
    a['sector']=sector(a['lat'],a['lon']);a['lsBin']=int(a['Ls']//10)*10
    return a

def qtile(seq,p):
    s=sorted(seq);i=(len(s)-1)*p;return s[math.floor(i)]*(math.ceil(i)-i)+s[math.ceil(i)]*(i-math.floor(i)) if i%1 else s[int(i)]
def circmean(a,scale,k):
    v=sum(k + ((x-k+scale/2)%scale-scale/2) for x in a)/len(a)%scale
    return 0.0 if math.isclose(v,scale,rel_tol=0,abs_tol=1e-10) else v

def aggregate(groups,my):
    rows=[]
    for key,passes in sorted(groups.items()):
        sec,ls,h,phase,view,selection=key
        all_records=[a for v in passes.values() for a in v];n=len(all_records)
        temps=[st.median(a['T'] for a in records) for records in passes.values()]
        mean=lambda k:st.mean([st.mean(a[k] for a in records) for records in passes.values()])
        # Equal-pass means are consistent with equal-pass median, not a dense-footprint weight.
        tmean=circmean([circmean([a['lt'] for a in records],24,h) for records in passes.values()],24,h)
        lonmean=circmean([circmean([a['lon'] for a in records],360,(sec%12)*30+15) for records in passes.values()],360,(sec%12)*30+15)
        row=dict(sector=sec,lsBin=ls,hour=h,phase=phase,view=view,selection=selection,my=my,n=n,nPass=len(passes),nDates=len({a['date'] for a in all_records}),T=st.median(temps),Tq25=qtile(temps,.25),Tq75=qtile(temps,.75),LsMean=mean('Ls'),LTMean=tmean,latMean=mean('lat'),lonMean=lonmean,TErrMean=mean('TErr'),dustMean=mean('dust'),dustErrMean=mean('dustErr'),iceMean=mean('ice'),iceErrMean=mean('iceErr'),TMin=min(a['T'] for a in all_records),TMax=max(a['T'] for a in all_records),TMean=mean('T'))
        actualP=[a['P'] for a in all_records if a['pqual']==0 and 0<a['P']<2000]
        row['PMean']=st.mean(actualP) if actualP else None;row['nPressure']=len(actualP)
        rows.append({k:round(v,8) if isinstance(v,float) else v for k,v in row.items()})
    return rows

def parse(paths,my=32):
    count=collections.Counter();sources=[];missing=[];groups=collections.defaultdict(lambda: collections.defaultdict(list));seen=set()
    for day,h in paths:
        id=f'{day}{h:02}_DDR'; p=WORK/(id+'.TAB');l=WORK/(id+'.LBL')
        if not (p.exists() and l.exists()):missing.append(id);continue
        raw=p.read_bytes();lbl=l.read_bytes();size,n,offset=label(lbl.decode('ascii'));size_expected=offset-1+size*n
        if len(raw)!=size_expected: raise ValueError(f'{id} wrong bytes {len(raw)} != {size_expected}')
        count['records']+=n;count['files']+=1;src={'id':id,'url':url(day,h)+'TAB','label':url(day,h)+'LBL','bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'labelSha256':hashlib.sha256(lbl).hexdigest(),'records':n,'recordBytes':size,'offset':offset}
        local=collections.Counter()
        for i in range(n):
            v=raw[offset-1+size*i:offset-1+size*(i+1)]
            assert len(v)==size and v[-1:]==b'\n' and v[:2] in(b'0,',b'1,')
            a=row_metrics(v,local)
            if a is None:continue
            if a['clock'] in seen:
                local['duplicate']+=1
                if a['Ls']>=240 and a['T']>165:local['duplicateWarm']+=1
                continue
            seen.add(a['clock']);a['date']=day
            keys=(a['sector'],a['lsBin'],a['hour'],a['phase'],a['view'])
            groups[keys+('allqc',)][int(a['orbit'])].append(a)
            if a['Ls']>=240 and a['T']>165:groups[keys+('warm',)][int(a['orbit'])].append(a)
        count.update(local);src['counts']=dict(local);sources.append(src)
    rows=aggregate(groups,my)
    support={}
    for view in ('nadir','oblique'):
     for selection in ('allqc','warm'):
      key=view+'_'+selection
      sub=[r for r in rows if (r['view'],r['selection'])==(view,selection)]
      good=[r for r in sub if r['nPass']>=2]
      pair=collections.defaultdict(set)
      for r in good:pair[(r['sector'],r['lsBin'])].add(r['phase'])
      support[key]=dict(rows=len(sub),supported=len(good),nRecords=sum(r['n'] for r in sub),nRecordsSupported=sum(r['n'] for r in good),hours=sorted(set(r['hour'] for r in good)),lsBins=sorted(set(r['lsBin'] for r in good)),sectors=sorted(set(r['sector'] for r in good)),phases={k:sum(r['phase']==k for r in good) for k in ('day','night')},pairedSectorLs=sum(len(v)==2 for v in pair.values()))
    return dict(schema='q18-mcs-ddr-v6.2-derived-1',b1CenterCm=316,sourceDataset='10.17189/6khc-s052',my=my,plannedFiles=len(paths),files=sources,missing=missing,counts=dict(count),support=support,rows=rows)
if __name__=='__main__':
    reserve=len(sys.argv)>1 and sys.argv[1]=='reserve'
    dates=[(dt.datetime.strptime(d,'%Y%m%d')+dt.timedelta(days=2061)).strftime('%Y%m%d') for d in PRIMARY] if reserve else PRIMARY+DIAGNOSTIC
    paths=[(d,h) for d in dates for h in HOURS]
    result=parse(paths,35 if reserve else 32)
    out=ROOT/('mcs-reserve.json' if reserve else 'mcs.json');tmp=out.with_suffix('.tmp');tmp.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n');tmp.replace(out)
    print(result['counts']);print(json.dumps(result['support'],indent=2));print('files',len(result['files']),'planned',result['plannedFiles'])
