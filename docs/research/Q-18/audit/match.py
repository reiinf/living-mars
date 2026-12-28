#!/usr/bin/env python3
"""Independent actual-volume closest physical rotation matcher of centikelvin hourly arrays.
No season wrap of finite model state; no hourly/season shifting to optimize score.
"""
import argparse, bisect, gzip, hashlib, json, math, sys
from pathlib import Path
from array import array
DAY=86400.; SOL=88775.

def unwrapped(angles):
    out=[]
    for a in angles:
        v=float(a)
        while out and v<out[-1]-180:v+=360
        if out and v<=out[-1]:raise ValueError('nonmonotonic season')
        out.append(v)
    return out

def season_time(L,ls):
    # Known forcing seasonal anchors are at d+.5 physical model Earth days.
    candidates=[ls+360*i for i in [-1,0,1,2]]
    a=min(candidates,key=lambda x:max(L[0]-x,x-L[-1],0))
    j=bisect.bisect_left(L,a)
    if j==0:return .5+(a-L[0])/(L[1]-L[0])
    if j==len(L):return len(L)-.5+(a-L[-1])/(L[-1]-L[-2])
    return j-.5+(a-L[j-1])/(L[j]-L[j-1])

def sector(row):
    assert row['lat0'] in [-60,-55] and 0<=row['lon0E']<360 and row['lon0E']%30==0
    return (row['lat0']+60)//5*12+row['lon0E']//30

def plan(L,row):
    i=sector(row);nominal=season_time(L,row['LsMean']);lt=row['LtMean']%24.;offset=(i%12+.5)/12
    base=24*(nominal*DAY/SOL+offset)
    rot=round((base-lt)/24)
    options=[]
    for nrot in [rot,rot-1,rot+1]:
        h=nrot*24+lt;a=math.floor(h);b=a+1;weight=h-a
        t=[(z/24-offset)*SOL/DAY for z in [a,b]]
        if min(t)<-1e-8 or max(t)>len(L)+1e-8:continue
        delta=abs(nominal-((h/24-offset)*SOL/DAY))
        if delta>1.1:continue # no distant phase extrapolation; at most about one physical sol
        opts=[]
        for time,x in zip(t,[a,b]):
            ds=[math.floor(time)]
            if abs(time-round(time))<1e-8:ds=[round(time)-1,round(time)]
            ds=[d for d in ds if 0<=d<len(L)]
            ix=[(d*24+i)*24+(x%24) for d in ds]
            opts.append(ix)
        if all(opts):options.append((delta,opts,weight,nrot))
    return sorted(options,key=lambda o:o[0])

def load(p,expected,shape):
    raw=gzip.decompress(p.read_bytes()); assert hashlib.sha256(raw).hexdigest()==expected,(p,'sha')
    assert len(raw)==math.prod(shape)*2
    a=array('H');a.frombytes(raw)
    if sys.byteorder!='little':a.byteswap()
    return a

def sample(cache,options,mixed=(),sensor=None):
    # Every candidate shares geometry; choose a common pair; never search for best fit.
    for delta,opts,w,nrot in options:
        E={name:[[a[ix] for ix in h if a[ix]>0] for h in opts] for name,a in cache.items()}
        if any(not l or not r for l,r in E.values()):continue
        if any(len({*l})>1 or len({*r})>1 for l,r in E.values()):raise ValueError('duplicate boundary sample differs')
        def interp(name,l,r):
            a,b=l[0]/100,r[0]/100
            if name in mixed and sensor=='MCS':
                z=1.438776877*316;u=(1-w)/math.expm1(z/a)+w/math.expm1(z/b);return z/math.log1p(1/u)
            if name in mixed and sensor=='TES':return ((1-w)*a**4+w*b**4)**.25
            return a*(1-w)+b*w
        return {'phaseDeltaEarthDays':delta,'rotation':nrot,'interpFraction':w,'pred':{name:interp(name,l,r) for name,(l,r) in E.items()}}
    return None

def read_rows(path,sensor):
    data=json.loads(Path(path).read_text());rr=data['rows']
    out=[]
    for j,r in enumerate(rr):
        # Source JSON adapter: retain actual matched seasonal/local time and sensor.
        t={**r,'id':f'{sensor}{r.get("my","")}:{j}','sensor':sensor}
        if sensor=='MCS':
            k=r['sector']; t.update(lat0=-55-5*(k//12),lon0E=30*(k%12),TbK=r['T'],LtMean=r['LTMean'],primary=(r['selection']=='warm' and r['view']=='nadir' and r['nPass']>=2))
            assert t['lat0']<=r['latMean']<=t['lat0']+5 and t['lon0E']<=r['lonMean']<=t['lon0E']+30,(sensor,k,r['latMean'],r['lonMean'])
        for key in ['my','lat0','lon0E','LsMean','LtMean','TbK']:
            if key not in t:raise KeyError((key, sensor, t))
        out.append(t)
    return out

def build(index,paths):
    meta=json.loads(index.read_text());cfg=meta['meta']['bank'];shape=meta['meta']['shape'];Ls=meta['meta']['Ls'];assert shape==[len(Ls),24,24]
    L=unwrapped(Ls); cache={};mixed={'MCS':{},'TES':{}};excluded=[];checks=meta['checks']
    casefiles=index.parent
    for c in cfg:
        name=c['name'];v=checks[name]
        if c['n']==1:excluded.append(name);assert v['thermalSamples']==0;continue
        a=load(casefiles/(name+'.temp.u16le.gz'),v['temperatureRawSHA'],shape)
        # Independent coverage check on stored local times and no false observations.
        expected_samples=0;bad=0;actual=0
        for d in range(shape[0]):
            for i in range(24):
                start=24*(d*DAY/SOL+(i%12+.5)/12);end=24*((d+1)*DAY/SOL+(i%12+.5)/12)
                hours={h%24 for h in range(math.floor(start+1e-9)+1, math.floor(end+1e-9)+1)}
                got={h for h in range(24) if a[(d*24+i)*24+h]>0}
                expected_samples+=len(hours);actual+=len(got);bad+=len(hours^got)
        assert bad==0,(name,'hour support',bad)
        assert actual==v['thermalSamples'] and actual==expected_samples
        cache[name]=a
        for sensor,kind in [('MCS','B316'),('TES','Bbolo')]:
            if kind+'RawSHA' in v:
                b=load(casefiles/(name+'.'+kind+'.u16le.gz'),v[kind+'RawSHA'],shape)
                assert all(bool(x)==bool(y) for x,y in zip(a,b)),(name,kind,'mixed support');mixed[sensor][name]=b
    rows=sum([read_rows(p,s) for s,p in paths],[]);pred={};geom={};missing=[]
    for row in rows:
        sensor=row['sensor'];result=sample({**cache,**mixed[sensor]},plan(L,row),mixed[sensor],sensor);rid=row['id']
        if result is None:missing.append(rid);pred[rid]={k:None for k in cache};continue
        pred[rid]=result.pop('pred');geom[rid]=result
    return {'units':'K model kinetic, except independently integrated mixed facets use unit-emissivity radiance-equivalent K; observation row TbK brightness','indexSHA256':hashlib.sha256(index.read_bytes()).hexdigest(),'cases':list(cache),'rows':rows,'predictions':pred,'geometry':geom,'missing':missing,'excludedDailyUnresolved':excluded,'mixedOperators':{k:list(v) for k,v in mixed.items()}}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('index',type=Path);p.add_argument('out',type=Path);p.add_argument('--tes',type=Path,required=True);p.add_argument('--mcs',type=Path,required=True);p.add_argument('--mcs-reserve',type=Path);args=p.parse_args()
    paths=[('TES',args.tes),('MCS',args.mcs)]+([('MCS',args.mcs_reserve)] if args.mcs_reserve else []);out=build(args.index,paths);raw=(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n').encode();args.out.write_bytes(gzip.compress(raw,compresslevel=9,mtime=0) if args.out.suffix=='.gz' else raw)
if __name__=='__main__':main()
