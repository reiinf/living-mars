#!/usr/bin/env python3
"""Download exact checked public numeric source files; no raw source redistribution."""
import argparse,concurrent.futures,hashlib,json,time,zipfile,io
from pathlib import Path
from urllib.request import urlopen,Request
from urllib.error import URLError
HERE=Path(__file__).resolve().parent
def verify(data,r):
 if hashlib.sha256(data).hexdigest()!=r['sha256']:raise ValueError('SHA256 mismatch')
 if 'md5' in r and hashlib.md5(data).hexdigest()!=r['md5']:raise ValueError('MD5 mismatch')
 if 'tiffSHA256'in r:
  with zipfile.ZipFile(io.BytesIO(data)) as z:
   if z.namelist()!=[r['expectedTIFF']] or hashlib.sha256(z.read(r['expectedTIFF'])).hexdigest()!=r['tiffSHA256']:raise ValueError('TIFF payload mismatch')
def fetch(cache,name,r):
 p=cache/name
 if p.exists():
  try:verify(p.read_bytes(),r);return name
  except ValueError:pass
 for i in range(3):
  for url in [r['url']]+r.get('alternates',[]):
   try:
    with urlopen(Request(url,headers={'User-Agent':'Mozilla/5.0'}),timeout=90) as q:
     b=q.read(10_000_001)
    if len(b)>10_000_000:raise ValueError('source too large')
    verify(b,r);p.write_bytes(b);return name
   except (URLError,ValueError,TimeoutError):pass
  time.sleep(2**i)
 raise RuntimeError(name+' cannot be fetched with verified checksum; no replacement guessed.')
def main():
 p=argparse.ArgumentParser();p.add_argument('cache',type=Path);a=p.parse_args();a.cache.mkdir(parents=True,exist_ok=True)
 m=json.loads((HERE/'sources.json').read_text())
 with concurrent.futures.ThreadPoolExecutor(4) as t:
  for n in t.map(lambda a0:fetch(a.cache,*a0),m['files'].items()):print(n,'SHA verified',flush=True)
if __name__=='__main__':main()
