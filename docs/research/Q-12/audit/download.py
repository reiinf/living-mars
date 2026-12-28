#!/usr/bin/env python3
"""Download exact metadata-selected PDS profiles; never replace by fit."""
from pathlib import Path
import subprocess,concurrent.futures,hashlib,json,gzip
here=Path(__file__).resolve().parent
data=json.loads((here/'selected.json').read_text())
base='https://atmos.nmsu.edu/PDS/data/mors_1101/'
out=here/'raw';out.mkdir(exist_ok=True)
def one(x):
 dest=out/x['id'];url=base+x['path']
 if not dest.exists() or dest.stat().st_size==0:
  p=subprocess.run(['curl','-fsSL','--retry','2','--retry-delay','1','--connect-timeout','10','--max-time','30',url,'-o',str(dest)+'.tmp'],capture_output=True,text=True)
  if p.returncode:return {'id':x['id'],'url':url,'error':p.stderr.strip()}
  (Path(str(dest)+'.tmp')).replace(dest)
 b=dest.read_bytes()
 return {'id':x['id'],'url':url,'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:results=list(ex.map(one,data['selected']))
(here/'raw-manifest.json').write_text(json.dumps(results,indent=2)+'\n')
print('got',sum('sha256'in x for x in results),'failed',[x for x in results if 'error'in x])
first=data['selected'][0]['path'].replace('.tps','.lbl')
subprocess.run(['curl','-fsSL','--max-time','30',base+first,'-o',str(out/'example-tps.lbl')],check=True)

