"""Matched finite fast-limit and timestep controls; same actual Q81 run."""
from pathlib import Path
import sys,importlib.util,json,hashlib,time
P=Path(__file__).resolve().parent

def load(name,path):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
m=load('q81_extra_model',P/'model.py');diag=load('q81_extra_diag',P/'diagnostics.py')
sha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest();rows=[]
for cfg in [dict(bulk_hours=6.,mix_hours=None,steps=2748),dict(bulk_hours=.25,mix_hours=.25,steps=1374)]:
 t=time.process_time();F=m.q70.forcing(18,cfg['steps'])
 try:
  r,data=m.run(**cfg,forcing_input=F);r.update(status='pass',CPU=time.process_time()-t,densityAndUnsupportedGas=diag.diagnostics(data,18,F));rows.append(r);print(cfg,r['capPeaks'],r['surfaceAndColumn'],r['densityAndUnsupportedGas'],flush=True)
 except (ValueError,RuntimeError,FloatingPointError) as ex:
  r=dict(**cfg,status='fail closed',reason=str(ex),CPU=time.process_time()-t);rows.append(r);print(r,flush=True)
 (P/'extras-results.json').write_text(json.dumps(dict(modelSha=sha,diagnosticsSha=hashlib.sha256((P/'diagnostics.py').read_bytes()).hexdigest(),runs=rows),indent=2,allow_nan=False))
assert hashlib.sha256((P/'model.py').read_bytes()).hexdigest()==sha
