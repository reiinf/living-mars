#!/usr/bin/env python3
"""Read direct TES BOL+GEO fixed-length tables. Archive only preselected raw paired rows;
full tables can be fetched with --fetch and are SHA-pinned. No use of OLR."""
from pathlib import Path
import argparse, csv, gzip, hashlib, io, json, math, re, statistics as st, struct, tarfile, urllib.request
H=Path(__file__).resolve().parent
BASE='https://pds-geosciences.wustl.edu/mgs/mgs-m-tes-3-tsdr-v2'
FILES={1289:('2002-07-23','63cd0803dbc1687cccc6b36f087b4db1d82fc0e22a33fd22f969c6dab1742b85','60377269d1d4d07152dad7117e3e74faf5c84a6c232142194ad65783265830db'),
1310:('2003-02-08','9203dacab7945d713735e736c500cc3fa77599230ed8aa3f8c1de451e60f8073','59b6a633bb7004858a71ca738e7a54e8cc2b45e7779d0e07048e9f7e4e120a6c'),
1332:('2003-07-19','c4bae3cabf3749c796b96a2251a3519190055ccc19d9ea5101a8064e86dd70a0','04edaa4237c9c91aeab737f1aacc3bfde410512d2eb08d85c06795c1c9a1c656'),
1357:('2003-12-12','53113ea76482bc4bee6e953ca470da265a230074ed0daf4651544c46f2397a91','89ae7e5002a1776f701417089e5f4f52b4bb1e5e4d2fe94eec0c2e47825307e0')}
sha=lambda x: hashlib.sha256(x).hexdigest()
def getfile(work,v,k,expected,fetch=False):
    name=f'{k}{v%1000}01.tab'; url=f'{BASE}/mgst_{v}/data/mars/{name}'
    p=work/name
    if not p.exists() and fetch:
        p.parent.mkdir(parents=True,exist_ok=True)
        with urllib.request.urlopen(urllib.request.Request(url,headers={'Accept-Encoding':'identity'}),timeout=180) as r:
            x=r.read()
        if sha(x)!=expected: raise ValueError(f'wrong source: {name}')
        p.write_bytes(x)
    x=p.read_bytes()
    if sha(x)!=expected: raise ValueError(f'wrong source: {name}')
    return x, url
def label(x,size):
    raw=x[:4096].decode('ascii','ignore')
    def prop(k):return re.search(r'^\s*'+re.escape(k)+r'\s*=\s*(.*?)\s*$',raw,re.M).group(1).strip('"')
    assert prop('PDS_VERSION_ID')=='PDS3'
    assert prop('RECORD_TYPE')=='FIXED_LENGTH' and int(prop('RECORD_BYTES'))==size
    n=int(prop('LABEL_RECORDS'));assert int(prop('^TABLE'))==n+1
    assert len(x)==int(prop('FILE_RECORDS'))*size
    r=int(prop('ROWS'));assert r+n==int(prop('FILE_RECORDS'))
    return x[:n*size],memoryview(x)[n*size:],{k:prop(k) for k in ('PRODUCT_ID','START_TIME','STOP_TIME','START_ORBIT_NUMBER','STOP_ORBIT_NUMBER','RECORD_BYTES','LABEL_RECORDS','ROWS','^STRUCTURE','DATA_SET_ID')}
# Exact label byte offsets (1-indexed PDS).
def geo(x):
    u=lambda i:struct.unpack_from('>H',x,i-1)[0]; s=lambda i:struct.unpack_from('>h',x,i-1)[0]
    return dict(clock=struct.unpack_from('>I',x)[0],det=x[4],lon=u(6)*.01,lat=s(8)*.01,phase=u(10)*.01,emission=u(12)*.01,incidence=u(14)*.01,Ls=u(18)*.01,targetAltKm=u(30)*.01,LT=u(34)*.001,solarDistanceKm=u(36)*10000,geoCal=bytes(x[39:43]).decode('ascii','replace'))
def bol(x):
    return dict(clock=struct.unpack_from('>I',x)[0],det=x[4],tic=x[5],radiance=struct.unpack_from('>f',x,10)[0],lambert=struct.unpack_from('>f',x,14)[0],visCal=bytes(x[24:26]).decode('ascii','replace'),quality=struct.unpack_from('>H',x,28)[0])
def key(a):return a['clock'],a['det']
def geom_ok(g):
    return (1<=g['det']<=6 and -90<=g['lat']<90 and 0<=g['lon']<360 and 0<=g['Ls']<360 and
            0<=g['emission']<=10 and 0<=g['incidence']<=75 and 0<=g['phase']<180 and
            g['targetAltKm']==0 and 10<=g['LT']<=16.5 and 2.0e8<g['solarDistanceKm']<2.6e8)
def latlon(g):return (math.floor((g['lat']+90)/5),math.floor(g['lon']/30))
def rank(v,g):return hashlib.sha256(f"{v}:{g['clock']}:{g['det']}".encode()).digest()
def choose(v,G,B):
    bolkeys={}
    for i in range(len(B)//30):
        x=B[i*30:(i+1)*30];k=(struct.unpack_from('>I',x)[0],x[4])
        bolkeys[k]=i if k not in bolkeys else -1
    groups={};counts=dict(geoRows=len(G)//43,bolRows=len(B)//30,geomAccepted=0,unmatchedOrAmbiguous=0,selected=0)
    for i in range(len(G)//43):
        x=G[i*43:(i+1)*43];g=geo(x)
        if not geom_ok(g):continue
        counts['geomAccepted']+=1
        j=bolkeys.get(key(g),-1)
        if j<0:counts['unmatchedOrAmbiguous']+=1;continue
        groups.setdefault(latlon(g),[]).append((rank(v,g),i,j,g['clock']))
    out=[]
    for group,items in sorted(groups.items()):
        selected=[]
        for _,i,j,clock in sorted(items):
            if any(abs(clock-c)<600 for c in selected):continue
            selected.append(clock)
            out.append((i,j,bytes(G[i*43:(i+1)*43]),bytes(B[j*30:(j+1)*30])))
            if len(selected)==3:break
    counts['selected']=len(out)
    return out,counts
def archive(work,fetch=False):
    files={};index={}
    for v,(target,gh,bh) in FILES.items():
        g,gu=getfile(work,v,'geo',gh,fetch);b,bu=getfile(work,v,'bol',bh,fetch)
        gl,G,gm=label(g,43);bl,B,bm=label(b,30)
        out,counts=choose(v,G,B)
        files[f'geo{v}.label']=gl;files[f'bol{v}.label']=bl
        files[f'pairs{v}.bin']=b''.join(struct.pack('>II',i,j)+g+b for i,j,g,b in out)
        index[str(v)]={'targetDate':target,'group':'reference' if v<1332 else 'holdout',
            'geo':{'url':gu,'sha256':gh,'bytes':len(g),'label':gm},
            'bol':{'url':bu,'sha256':bh,'bytes':len(b),'label':bm},'counts':counts}
    files['index.json']=json.dumps(index,indent=2).encode()+b'\n'
    # public label schema from exact PDS v2 source; these are not the attached table labels.
    for k in ['bol','geo']:
        files[k+'.fmt']=(work/(k+'.fmt')).read_bytes()
    raw=io.BytesIO()
    with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,filename='') as z:
        with tarfile.open(fileobj=z,mode='w') as t:
            for n,x in sorted(files.items()):
                ti=tarfile.TarInfo(n);ti.size=len(x);ti.mtime=0;ti.mode=0o644;t.addfile(ti,io.BytesIO(x))
    return raw.getvalue()
def quant(x,p):
    x=sorted(x);i=(len(x)-1)*p;lo=math.floor(i);hi=math.ceil(i)
    return x[lo]+(x[hi]-x[lo])*(i-lo)
def stats(x):return {'n':len(x),'min':min(x),'q10':quant(x,.1),'mean':st.mean(x),'median':st.median(x),'q90':quant(x,.9),'max':max(x),'sd':st.stdev(x) if len(x)>1 else 0}
def reduce(path):
    with tarfile.open(path,'r:gz') as t:
        I=json.load(t.extractfile('index.json'));out={};allrows=[]
        for v,(target,gh,bh) in FILES.items():
            idx=I[str(v)]
            assert idx['geo']['sha256']==gh and idx['bol']['sha256']==bh
            x=t.extractfile(f'pairs{v}.bin').read();assert len(x)%81==0
            counts=dict(selected=len(x)//81,invalidRadiometry=0,lampGap=0,valid=0)
            rows=[];cl={}
            for off in range(0,len(x),81):
                i,j=struct.unpack_from('>II',x,off)
                g=geo(x[off+8:off+51]);b=bol(x[off+51:off+81])
                assert key(g)==key(b) and geom_ok(g)
                assert i<idx['counts']['geoRows'] and j<idx['counts']['bolRows']
                if b['quality']&0x1000:counts['lampGap']+=1;continue
                if not (math.isfinite(b['radiance']) and math.isfinite(b['lambert']) and b['radiance']>0 and 0<b['lambert']<=1.5):
                    counts['invalidRadiometry']+=1;continue
                mu=math.cos(math.radians(g['incidence']))
                rAU=g['solarDistanceKm']/149597870.7
                calc=b['radiance']/(.01666/rAU**2*mu)
                z=dict(v=v,geoRow=i,bolRow=j,**g,tic=b['tic'],visCal=b['visCal'],quality=b['quality'],
                       radWm2sr=b['radiance']*10000,A=b['lambert'],A_recalculated=calc,mu=mu,rAU=rAU,
                       A_zeroLevel3sigma=1e-5/(.01666/rAU**2*mu),A_relativeLamp1pct=.01*b['lambert'])
                rows.append(z);cl.setdefault(latlon(g),[]).append(z)
            counts['valid']=len(rows);allrows.extend(rows)
            bands=[]
            for j in sorted({k[0] for k in cl}):
                cells=sorted(k for k in cl if k[0]==j)
                a=[st.mean(z['A'] for z in cl[k]) for k in cells]
                flat=[z for k in cells for z in cl[k]]
                # Cell-average values with equal lon represented, independent of sample density.
                def cmean(key):return st.mean(st.mean(z[key] for z in cl[k]) for k in cells)
                bands.append(dict(latCenter=-87.5+5*j,cells=len(cells),lonBins=[k[1] for k in cells],scoreEligible=len(cells)>=6,n=len(flat),
                    Ls=cmean('Ls'),LT=cmean('LT'),incidence=cmean('incidence'),emission=cmean('emission'),phase=cmean('phase'),mu=cmean('mu'),
                    albedo=stats(a),radWm2sr=cmean('radWm2sr'),cellMeans=a,
                    instrumentAllowance=cmean('A_zeroLevel3sigma')+cmean('A_relativeLamp1pct')))
            out[str(v)]=dict(index=idx,counts=counts,geometry={k:stats([z[k] for z in rows]) for k in ['Ls','LT','lat','phase','incidence','emission','rAU']},
                calibration=dict(recomputedVsArchiveAbs=stats([abs(z['A_recalculated']-z['A']) for z in rows]),albedo=stats([z['A'] for z in rows]),radianceWm2sr=stats([z['radWm2sr'] for z in rows]),zeroLevel3sigmaA=stats([z['A_zeroLevel3sigma'] for z in rows]),relativeLamp1pctA=stats([z['A_relativeLamp1pct'] for z in rows])),
                bands=bands)
        return {'source':'MGS-M-TES-3-TSDR-V2.0','archiveSHA256':sha(Path(path).read_bytes()),'products':out,'rows':allrows}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--summary',action='store_true');p.add_argument('--extract',action='store_true');p.add_argument('--fetch',action='store_true');p.add_argument('--work',type=Path,default=H/'working');p.add_argument('--archive',type=Path,default=H/'tes-sw-rows.tar.gz')
    a=p.parse_args()
    if a.extract:a.archive.write_bytes(archive(a.work,a.fetch))
    out=reduce(a.archive)
    if a.summary:out.pop('rows')
    print(json.dumps(out,indent=2))

