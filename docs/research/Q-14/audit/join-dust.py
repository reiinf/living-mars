#!/usr/bin/env python3
"""Use independently measured same-year gridded IR τ at closest local cell.
Only external optical input; no selection on visual brightness."""
from pathlib import Path
import argparse, datetime as dt, gzip, hashlib, importlib.util, io,json,math,tarfile,urllib.request
H=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('newtes',H/'tes-new.py');tes=importlib.util.module_from_spec(spec);spec.loader.exec_module(tes)
CHOICE=[(27,92),(24,284),(24,444),(24,587)]
STEMS=[f'TES_CDODMAP_IR_MY{y}_SOY{s+i:03}' for y,s in CHOICE for i in [-1,0,1]]
names=sorted([f'{s}.{ext}' for s in STEMS for ext in ['dat','txt']]+['TES_CDODMAP_IR_MY27_SOY092.xml','TES_CDODMAP_IR_MY24_SOY284.xml'])
BASE='https://atmos.nmsu.edu/PDS/data/PDS4/mgs_tes_atmos_dust-ice/data_IR_Dust_Optical_Depth_Maps'
def url(name):
 y=int(name.split('_MY')[1][:2]);s=int(name.split('_SOY')[1][:3])
 return f'{BASE}/MY{y}/month_{s//56+1:02}/{name}'
def archive(work,fetch):
    files={};index={}
    for n in names:
        p=work/n
        if not p.exists() and fetch:
            with urllib.request.urlopen(urllib.request.Request(url(n),headers={'User-Agent':'Mars-Q14 independent research fixture'}),timeout=120) as r:b=r.read()
            p.write_bytes(b)
        x=p.read_bytes()
        files[n]=x;index[n]={'sha256':sha(x),'bytes':len(x),'url':url(n)}
    files['index.json']=json.dumps(index,indent=2).encode()+b'\n'
    raw=io.BytesIO()
    with gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,filename='') as z:
        with tarfile.open(fileobj=z,mode='w') as t:
            for n,x in sorted(files.items()):
                ti=tarfile.TarInfo(n);ti.size=len(x);ti.mtime=0;ti.mode=0o644;t.addfile(ti,io.BytesIO(x))
    return raw.getvalue()
def east(lon):return ((lon+180)%360)-180
def nearestcell(lon,lat):
    # grid centers exact: East -180, -174,...174; latitude -88.5...88.5.
    return (east(6*math.floor((lon+3)/6)),max(-88.5,min(88.5,-88.5+3*math.floor((lat+90)/3))))
def join(dust,tpath):
    T=tes.read(tpath);out=[];products=T['products']
    with tarfile.open(dust,'r:gz') as f:
        I=json.load(f.extractfile('index.json'));assert sorted(I)==names
        def read(n):
            x=f.extractfile(n).read();assert sha(x)==I[n]['sha256'] and len(x)==I[n]['bytes'];return x
        for n in names:
            if n.endswith('xml'):
                x=read(n)
                assert b'Areocentric East longitude' in x and b'total atmospheric column' in x and b'CDOD at 9.3 micron and 610 Pa' in x
        maps=[]
        for stem in STEMS:
            a,b,my,sol,Ls=read(stem+'.txt').decode().splitlines()[1].split()
            x=read(stem+'.dat').decode().splitlines();assert x[0]=='LON LAT CDODNUM CDODTW CDODREL CDOD610 CDOD610UNC CDOD610RMSD CDODTOT CDODTOTUNC'
            cells={}
            for r in x[1:]:
                v=list(map(float,r.split()));assert len(v)==10
                cells[(v[0],v[1])]=v[2:]
            assert len(cells)==3600
            maps.append({'stem':stem,'my':int(my),'sol':int(sol),'Ls':float(Ls),'startUTC':a,'stopUTC':b,'cells':cells})
        for z in T['rows']:
            p=products[str(z['v'])];start=p['index']['geo']['label']['START_TIME']+'Z';stop=p['index']['geo']['label']['STOP_TIME']+'Z'
            m=min((m for m in maps if m['my']==z['my']),key=lambda m:abs(m['Ls']-z['Ls']))
            dist=abs(m['Ls']-z['Ls']);support=dist<=1 and m['startUTC']<=start and m['stopUTC']>=stop
            lon,lat=nearestcell(z['eastLon'],z['lat']);num,tw,rel,t610,u610,rmsd,tlocal,ulocal=m['cells'][(lon,lat)]
            known=support and num>0 and rel>=.8 and tw>=0 and min(t610,u610,tlocal,ulocal)>=0
            z=dict(z)
            z['dustMap']={'MY':m['my'],'sol':m['sol'],'Ls':m['Ls'],'startUTC':m['startUTC'],'stopUTC':m['stopUTC'],'deltaLs':dist,'timeSupport':support,
                'gridEastLon':lon,'gridLat':lat,'count':int(num) if num>=0 else None,'timeWindowSols':tw if tw>=0 else None,'reliability':rel if rel>=0 else None,
                'tau93Local':tlocal if known else None,'tau93LocalUNC':ulocal if known else None,'tau93At610Pa':t610 if known else None,'tau93At610PaUNC':u610 if known else None,'tauVisApprox':2.6*tlocal if known else None,
                'tauVisUNCApprox':2.6*ulocal if known else None,'known':known}
            out.append(z)
    coverage={}
    for v,p in products.items():
        rows=[z for z in out if z['v']==int(v)];known=[z for z in rows if z['dustMap']['known']]
        bands={};cells={}
        for z in known:
            lat,lon=tes.q.latlon(z);cells.setdefault(lat,set()).add(lon)
        elig=sum(len(c)>=6 for c in cells.values())
        coverage[v]={'my':p['index']['my'],'observations':len(rows),'knownLocalDustRows':len(known),'temporalSupportRows':sum(z['dustMap']['timeSupport'] for z in rows),'knownDustEligibleBands':elig,'mapSolsUsed':sorted(set(z['dustMap']['sol'] for z in rows)),
            'knownTauVis':tes.q.stats([z['dustMap']['tauVisApprox'] for z in known]) if known else None,'knownTauVisUncertainty':tes.q.stats([z['dustMap']['tauVisUNCApprox'] for z in known]) if known else None}
    return {'method':'New MY24/MY27 TES BOL/GEO visible observations with same-year reconstructed IR dust local cell (6x3°; source window may span 7 sols); column9 local not normalized column6. τvis=2.6τ93 approximated. No fallback in primary score. No fit to visual value.','sourceSHA':sha(Path(dust).read_bytes()),'tesSHA':sha(Path(tpath).read_bytes()),'sources':I,'coverage':coverage,'rows':out}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--extract',action='store_true');a.add_argument('--fetch',action='store_true');a.add_argument('--summary',action='store_true');a.add_argument('--work',type=Path,default=H/'working');a.add_argument('--dust',type=Path,default=H/'dust-new-maps.tar.gz');a.add_argument('--tes',type=Path,default=H/'tes-new-rows.tar.gz');p=a.parse_args()
    if p.extract:p.dust.write_bytes(archive(p.work,p.fetch))
    z=join(p.dust,p.tes)
    if p.summary:z.pop('rows')
    print(json.dumps(z,indent=2))

