#!/usr/bin/env python3
"""Retrieve verified NASA/PDS latitude strips, never browser preview images."""
import argparse, concurrent.futures, hashlib, json, os, re, tempfile, time
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import URLError, HTTPError

HERE=Path(__file__).resolve().parent
def check_label(b,n,s):
    txt=b.decode('ascii')
    def key(k):
        m=re.search(r'^\s*'+k+r'\s*=\s*([^\r\n]+)',txt,re.M)
        if m is None: raise ValueError(f'{n}: no {k}')
        return m.group(1).lstrip('"').split('"')[0].split()[0]
    ppd=s['ppd']; west=s.get('westEdge',-180)
    expected={'LINES':180*ppd,'LINE_SAMPLES':360*ppd,'SAMPLE_BITS':32 if s['dtype']=='<f4' else 8 if s['dtype']=='u1' else 16,'SAMPLE_TYPE':'PC_REAL' if s['dtype']=='<f4' else 'MSB_INTEGER','POSITIVE_LONGITUDE_DIRECTION':'EAST','COORDINATE_SYSTEM_NAME':'PLANETOCENTRIC'}
    if any(str(v)!=key(k) for k,v in expected.items()):raise ValueError(f'{n}: unrecognized storage or geometry')
    for k,v in {'EASTERNMOST_LONGITUDE':west+360,'WESTERNMOST_LONGITUDE':west,'MINIMUM_LATITUDE':-90,'MAXIMUM_LATITUDE':90,'MAP_RESOLUTION':ppd,'MAP_PROJECTION_ROTATION':0}.items():
        if float(key(k))!=v:raise ValueError(f'{n}: invalid {k}')
    if int(key('RECORD_BYTES'))*int(key('FILE_RECORDS'))!=s['fullBytes']:raise ValueError(f'{n}: inconsistent file length')
    if 'SIMPLE CYLINDRICAL' not in txt:raise ValueError(f'{n}: not equal angle')
def digest(b):return hashlib.sha256(b).hexdigest()
def get(c,n,s):
    def checked_save(p,b,sha):
        if digest(b)!=sha:raise ValueError(f'{p.name}: SHA mismatch')
        with tempfile.NamedTemporaryFile(dir=p.parent,delete=False) as t:t.write(b);nm=t.name
        os.replace(nm,p)
    lp=c/(n+'.lbl');sp=c/(n+'.img.slice')
    if not lp.exists() or digest(lp.read_bytes())!=s['label_sha256']:
        with urlopen(s['label_url'],timeout=90) as r:b=r.read(131072)
        checked_save(lp,b,s['label_sha256'])
    check_label(lp.read_bytes(),n,s)
    if not sp.exists() or digest(sp.read_bytes())!=s['slice_sha256']:
        lo,hi=s['inclusiveRange']; size=hi-lo+1;full=s['fullBytes']
        with urlopen(Request(s['img_url'],headers={'Range':f'bytes={lo}-{hi}','Accept-Encoding':'identity'}),timeout=120) as r:
            if r.status==206 and r.headers.get('Content-Range')==f'bytes {lo}-{hi}/{full}':
                b=r.read(size+1)
                if len(b)!=size:raise ValueError(f'{n}: truncated range')
            elif r.status==200:
                data=r.read(full+1)
                if len(data)!=full:raise ValueError(f'{n}: expected full PDS file')
                b=data[lo:hi+1]
            else:raise ValueError(f'{n}: bad range or upstream status {r.status}')
        checked_save(sp,b,s['slice_sha256'])
    return n
def fetch_item(c,n,s):
    for i in range(4):
        try:return get(c,n,s)
        except URLError as exc:
            if i>=3 or (isinstance(exc,HTTPError) and exc.code not in [429,500,502,503,504]):raise
            time.sleep(2**i)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cache',type=Path);a=p.parse_args()
    a.cache.mkdir(parents=True,exist_ok=True)
    s=json.loads((HERE/'sources.json').read_text())
    with concurrent.futures.ThreadPoolExecutor(4) as t:
        for name in t.map(lambda kv:fetch_item(a.cache,*kv),{**s['tes'],**s['terrain']}.items()):print(name,'OK',flush=True)
if __name__=='__main__':main()
