"""MESA v1 range-window retrieval, never the global raster. Output to /tmp or specified path."""
from pathlib import Path
import math, json, os, subprocess, sys
q27=json.loads((Path(__file__).resolve().parents[2]/'Q-27/sources.json').read_text())
dest=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/q46-mesa');dest.mkdir(parents=True,exist_ok=True)
env={**os.environ,'GDAL_DISABLE_READDIR_ON_OPEN':'EMPTY_DIR','CPL_VSIL_CURL_ALLOWED_EXTENSIONS':'.tif','GDAL_HTTP_TIMEOUT':'15','GDAL_HTTP_MAX_RETRY':'1','GDAL_CACHEMAX':'64'}
for name,site in q27['sites'].items():
 c,r,N,_=site['window'];win=(c-512,r-512,2048,2048)
 for k,path in q27['files'].items():
  out=dest/f'{name}-{k}.bin';url='/vsicurl/'+q27['base']+path
  # ENVI binary is uncompressed; header records actual types and transform. Restrict exact rectangular subset.
  if out.exists() and out.with_suffix('.hdr').exists() and out.stat().st_size>=2048**2:continue
  out.unlink(missing_ok=True);out.with_suffix('.hdr').unlink(missing_ok=True)
  tif=out.with_suffix('.tif')
  cmd=['gdal_translate','-q','-srcwin',*map(str,win),'-co','COMPRESS=DEFLATE',url,str(tif)]
  if tif.exists() and tif.stat().st_size>10000:cmd=['true']
  p=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=140)
  if p.returncode:raise RuntimeError(f'{name}-{k}: rc={p.returncode} {p.stderr}')
  subprocess.run(['gdal_translate','-q','-of','ENVI',str(tif),str(out)],check=True,env={**os.environ,'GDAL_CACHEMAX':'64'},timeout=60)
  print(name,k,out.stat().st_size,flush=True)
