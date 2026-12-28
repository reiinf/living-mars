#!/usr/bin/env python3
"""Lossless public MCS sample slices; choose by geometry/hash before dust values."""
import argparse, csv, gzip, hashlib, io, json, math, re, struct, tarfile
from pathlib import Path
from fetch import DATES,HOURS,url
sha=lambda b:hashlib.sha256(b).hexdigest()
SCHEMA=['d29bd8df01f7e18028fcde573e9801dae5e6a4a8229bbbd9bb28e05cdf0373d3','4a0d991f460ed7c3942a33392cdc98a390177503dfaa7ad6b0a906d171dc6518']
HEAD_NAMES=['1','SCLK','ORB_NUM','L_S','LTST','PROFILE_LAT','PROFILE_LON','SOLAR_ZEN','GQUAL','P_QUAL','P_SURF','P_SURF_ERR','DUST_COLUMN','DUST_COLUMN_ERR','DUST_QUAL','T_QUAL','RQUAL','OBS_QUAL','SURF_QUAL','SURF_RAD']
LEVEL_NAMES=['1','PRES','T','T_ERR','DUST','DUST_ERR','ALT']
def schema(raw):
    out={}
    for o in re.findall(rb'OBJECT\s*=\s*COLUMN(.*?)END_OBJECT\s*=\s*COLUMN',raw,re.S):
        n=re.search(rb'NAME\s*=\s*(\w+)',o).group(1).decode();s=int(re.search(rb'START_BYTE\s*=\s*(\d+)',o).group(1))-1;w=int(re.search(rb'BYTES\s*=\s*(\d+)',o).group(1));out[n]=(s,w)
    return out
def cols(raw,schema,names):return {n:float(raw[schema[n][0]:sum(schema[n])]) for n in names}
def unpack_label(raw):
    s=raw.decode('ascii')
    def key(k):return re.search(r'^\s*'+k+r'\s*=\s*(.*?)\s*$',s,re.M).group(1)
    assert '"MRO-M-MCS-5-DDR-V6.2"'==key('DATA_SET_ID')
    offset=int(re.search(r'\^TABLE\s*=\s*\("[^"]+",\s*(\d+)<BYTES>\)',s).group(1))-1
    row=int(key('ROW_BYTES'));rows=int(key('ROWS'));assert row==17954 and int(key('START_BYTE'))==1050 and int(key('REPETITIONS'))==105 and int(key('BYTES'))==161
    return {'offset':offset,'rowBytes':row,'rows':rows,'startLs':float(key('START_SOLAR_LONGITUDE')),'stopLs':float(key('STOP_SOLAR_LONGITUDE')),'start':key('START_TIME'),'stop':key('STOP_TIME'),'product':key('PRODUCT_ID')}
def metadata_ok(h):
    return h['1']==0 and h['GQUAL'] in (0,6) and -90<=h['PROFILE_LAT']<90 and -180<=h['PROFILE_LON']<=180 and 0<=h['LTST']<1 and 0<=h['SOLAR_ZEN']<=180 and h['OBS_QUAL'] in (0,10,7,17,2,3,4,5,6)
def group(h):
    return (math.floor((h['PROFILE_LAT']+90)/10),math.floor(((h['PROFILE_LON']%360)+360)%360/30),int(.375<=h['LTST']<.875))
def build(work):
    index={};archive={};sources=json.loads((work/'fetch-index.json').read_text())
    fmt=[(work/n).read_bytes() for n in ('MCS_DDR1.FMT','MCS_DDR2.FMT')]
    assert [sha(b) for b in fmt]==SCHEMA
    for n,b in zip(('MCS_DDR1.FMT','MCS_DDR2.FMT'),fmt):archive[n]=b
    hschema,lschema=map(schema,fmt)
    selected=[]
    for my,days in DATES.items():
        for season,d in enumerate(days):
            pool={};dateSrc=[];metacount=0;allcount=0
            for h in HOURS:
                stem=d+h+'_DDR';ln=stem+'.LBL';tn=stem+'.TAB'
                if sources[ln].get('missing') or sources[tn].get('missing'):continue
                lab=(work/ln).read_bytes();tab=(work/tn).read_bytes();assert sha(lab)==sources[ln]['sha256'] and sha(tab)==sources[tn]['sha256']
                meta=unpack_label(lab);assert len(tab)-meta['offset']==meta['rowBytes']*meta['rows'];archive[ln]=lab
                idx=len(index);index[idx]={'date':d,'my':int(my[2:]),'season':season,'stem':stem,'label':sources[ln],'table':sources[tn],**meta}
                dateSrc.append(idx);allcount+=meta['rows']
                for i in range(meta['rows']):
                    off=meta['offset']+i*meta['rowBytes'];rec=tab[off:off+meta['rowBytes']]
                    a=cols(rec[:1049],hschema,HEAD_NAMES)
                    if not metadata_ok(a):continue
                    metacount+=1;g=group(a);rank=sha(f'Q15:{stem}:{a["SCLK"]:.3f}'.encode())
                    # only store raw header and required first 57 level bytes plus exact raw ALT field.
                    # Field offsets verified against PDS FMT when reading sample.
                    r=rec[:1049]+b''.join(rec[1049+k*161:1049+k*161+57]+rec[1049+k*161+130:1049+k*161+138] for k in range(105))
                    assert len(r)==1049+65*105
                    pool.setdefault(g,[]).append((rank,idx,i,a['ORB_NUM'],a['SCLK'],r))
            num=0
            for g,rs in sorted(pool.items()):
                rs.sort();first=rs[0];rr=[first];other=next((x for x in rs[1:] if x[3]!=first[3]),None)
                if other is None:other=next((x for x in rs[1:] if abs(x[4]-first[4])>=600),None)
                if other is not None:rr.append(other)
                for _,idx,i,_,_,r in rr:selected.append(struct.pack('>HI',idx,i)+r);num+=1
            print(f'{d}: all {allcount}, geometry-valid {metacount}, cells {len(pool)}, selected {num}',flush=True)
    records=b''.join(selected);archive['selected.bin']=records
    meta={'method':'MCS DDR V6.2. 8 preselected dates, 00/08/16 UTC. GQUAL=0 or corrected geometry GQUAL=6 (separate sensitivity) rows selected by deterministic hash, max two per 10deg latitude x30deg longitude x local solar clock node per date, different orbits preferred; no dust/temp selection. Raw source header and exact 65 bytes per pressure level preserved, source table SHA and original row offsets.','headerBytes':1049,'levelFragmentBytes':65,'recordIndexBytes':6,'records':len(selected),'profilesSHA':sha(records),'sources':index,'fetchSources':sources}
    archive['index.json']=json.dumps(meta,indent=2).encode()+b'\n'
    f=io.BytesIO()
    with gzip.GzipFile(fileobj=f,mode='wb',mtime=0,filename='') as gz:
        with tarfile.open(fileobj=gz,mode='w') as t:
            for n,b in sorted(archive.items()):i=tarfile.TarInfo(n);i.size=len(b);i.mtime=0;i.mode=0o644;t.addfile(i,io.BytesIO(b))
    return f.getvalue()
def read(archive):
    with tarfile.open(archive,'r:gz') as f:
        m=json.load(f.extractfile('index.json'));fmt=[f.extractfile(n).read() for n in ('MCS_DDR1.FMT','MCS_DDR2.FMT')];assert [sha(x) for x in fmt]==SCHEMA
        hs,ls=map(schema,fmt);assert all(sum(ls[n])<=57 for n in LEVEL_NAMES if n!='ALT') and ls['ALT']==(130,8)
        ls['ALT']=(57,8)
        for q in m['sources'].values():b=f.extractfile(q['stem']+'.LBL').read();assert sha(b)==q['label']['sha256']
        raw=f.extractfile('selected.bin').read();assert sha(raw)==m['profilesSHA'];step=6+1049+105*65;assert len(raw)==step*m['records']
        for k in range(0,len(raw),step):
            si,i=struct.unpack_from('>HI',raw,k);source=m['sources'][str(si)];assert i<source['rows'];r=raw[k+6:k+step]
            h=cols(r[:1049],hs,HEAD_NAMES);assert metadata_ok(h) and source['startLs']-.01<=h['L_S']<=source['stopLs']+.01
            levels=[cols(r[1049+j*65:1049+(j+1)*65],ls,LEVEL_NAMES) for j in range(105)]
            yield source,i,h,levels
def main():
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=Path(__file__).parent/'working');p.add_argument('--archive',type=Path,default=Path(__file__).parent/'mcs-slices.tar.gz');a=p.parse_args()
    z=build(a.work);a.archive.write_bytes(z);print('archive',len(z),sha(z),'rows',sum(1 for _ in read(a.archive)))
if __name__=='__main__':main()
