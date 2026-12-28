#!/usr/bin/env python3
"""Public MCS DDR V6.2 preselected dates; half-day interleaved UTC windows before data inspection."""
import urllib.request,concurrent.futures,hashlib,time,datetime,json,argparse
from pathlib import Path
DATES={'MY32':['20131103','20140522','20141030','20150325'],'MY33':['20150921','20160408','20160916','20170209']}
HOURS=['00','08','16']
BASE='https://atmos.nmsu.edu/PDS/data/'
def url(d,h,ext):
    y=int(d[:4]);m=int(d[4:6]);vol=2001+(y-2006)*12+m-9
    return f'{BASE}MROM_{vol}/DATA/{d[:4]}/{d[:6]}/{d}/{d}{h}_DDR.{ext}'
def main():
    p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=Path(__file__).parent/'working');p.add_argument('--threads',type=int,default=6);p=p.parse_args()
    p.work.mkdir(exist_ok=True,parents=True)
    jobs=[(d+h+f'_DDR.{e}',url(d,h,e)) for days in DATES.values() for d in days for h in HOURS for e in ('LBL','TAB')]
    for e in ('MCS_DDR1.FMT','MCS_DDR2.FMT'):jobs.append((e,BASE+'MROM_2087/LABEL/'+e))
    def go(t):
        n,u=t;dest=p.work/n
        for i in range(3):
            try:
                if dest.exists():b=dest.read_bytes()
                else:
                    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Living Mars Q15 research, PDS data'}),timeout=100) as r:b=r.read()
                    if not b or b[:6].lower()==b'<html>':raise ValueError('not data')
                    dest.write_bytes(b)
                print(n,len(b),hashlib.sha256(b).hexdigest(),flush=True)
                return n,{'url':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
            except Exception as e:print(n,repr(e),flush=True);time.sleep(i+1)
        return n,{'url':u,'missing':True}
    out=dict(concurrent.futures.ThreadPoolExecutor(p.threads).map(go,jobs))
    (p.work/'fetch-index.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
