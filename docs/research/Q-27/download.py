import os, math, subprocess, concurrent.futures, json
from pathlib import Path
base='https://planetarydems.s3.us-west-2.amazonaws.com/mars/mesa/v1/'
files={'dem':'dem/mesa_mars_dem_18m_v1.tif','mask':'dem/mesa_mars_dem_18m_v1_mask.tif','p90':'uncertainty/mesa_mars_uncertainty_p90_m_v1.tif'}
sites={'valles':(-13.9,-58.6),'hellas':(-42.4,70.5)}
W,H=1185494,592747
N=1024
root=Path(__file__).parent
manifest={}
jobs=[]
for name,(lat,lon) in sites.items():
    c=math.floor((lon+180)/360*W)-N//2
    r=math.floor((90-lat)/180*H)-N//2
    manifest[name]={'lat':lat,'lon':lon,'window':[c,r,N,N]}
    for k,path in files.items():
        out=root/f'{name}-{k}.tif'
        jobs.append((name,k,path,c,r,out))
def task(j):
    name,k,path,c,r,out=j
    cmd=['gdal_translate','-q','-srcwin',str(c),str(r),str(N),str(N),'-co','COMPRESS=DEFLATE','/vsicurl/'+base+path,str(out)]
    env={**os.environ,'GDAL_DISABLE_READDIR_ON_OPEN':'EMPTY_DIR','CPL_VSIL_CURL_ALLOWED_EXTENSIONS':'.tif','GDAL_HTTP_TIMEOUT':'15','GDAL_HTTP_MAX_RETRY':'1'}
    p=subprocess.run(cmd,env=env,capture_output=True,text=True,timeout=100)
    if p.returncode: raise RuntimeError(f'{name}-{k}: {p.stderr}')
    print(f'{name}-{k}: {out.stat().st_size} bytes',flush=True)
with concurrent.futures.ThreadPoolExecutor(3) as ex: list(ex.map(task,jobs))
(root/'sources.json').write_text(json.dumps({'base':base,'files':files,'sites':manifest,'width':W,'height':H},indent=2))
