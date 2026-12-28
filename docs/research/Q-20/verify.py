#!/usr/bin/env python3
"""Offline replay of Q-20 inputs→fits/dynamics→independent checks. Python 3.10+ and Node ≥18.
By default run within Living Mars repository; --repo points at the matching source checkout.
No network, no package installation, no writes into the published tree; reports go in TemporaryDirectory.
Optional --hudson-pdf: local pinned 2007 PDF (requires pdftotext and PyMuPDF).
Optional --map-cache: Q18 primary rasters already present (requires NumPy and Pillow).
No new Mars state is produced. Stop at the first discrepancy.
"""
import argparse, hashlib, json, math, os, subprocess, sys, tempfile
from pathlib import Path
H=Path(__file__).resolve().parent
def check_json(got,want,trail=''):
    # Numerical equivalence rather than byte identity across supported math libs.
    if isinstance(want,(float,int)) and not isinstance(want,bool):
        if not isinstance(got,(float,int)) or isinstance(got,bool) or not math.isclose(got,want,abs_tol=1e-12,rel_tol=1e-8):
            raise AssertionError((trail,got,want))
    elif isinstance(want,dict):
        assert isinstance(got,dict) and set(got)==set(want),(trail,'schema diff')
        for k in want:check_json(got[k],want[k],trail+'/'+k)
    elif isinstance(want,list):
        assert isinstance(got,list) and len(got)==len(want),(trail,'length diff')
        for i,(x,y) in enumerate(zip(got,want)):check_json(x,y,trail+'/'+str(i))
    else:assert got==want,(trail,got,want)
def same(p,q):check_json(json.loads(p.read_bytes()),json.loads(q.read_bytes()))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--repo',type=Path,default=H.parents[2]);ap.add_argument('--hudson-pdf',type=Path);ap.add_argument('--map-cache',type=Path);ap.add_argument('--chevrier-pdf',type=Path);args=ap.parse_args();repo=args.repo.resolve()
    obs=H/'observations';model=H/'model';th=H/'thermal';st=H/'sites';audit=H/'audit';python=sys.executable
    base={'data/world.json':'8b0f7ed92293e302c4043274cfc7cd7d2d667757f5d4dbbe24f16b58eb96214b','data/observation-clock.json':'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f'}
    for k,v in base.items():
        if digest(repo/k)!=v:raise ValueError('This is not the frozen VIII world/clock: '+k)
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','Q20_REPO':str(repo),'PYTHONUTF8':'1'}
    if args.map_cache:env['Q20_MAP_CACHE']=str(args.map_cache.resolve())
    elif 'Q20_MAP_CACHE' in env:del env['Q20_MAP_CACHE']
    def cmd(*a,cwd=H,cap=False):
        return subprocess.run([str(x) for x in a],cwd=cwd,env=env,check=True,stdout=subprocess.PIPE if cap else None).stdout
    def py(*a,**kw): return cmd(python,'-B',*a,**kw)
    with tempfile.TemporaryDirectory(prefix='mars-q20-') as tmp:
        tmp=Path(tmp);out=tmp/'result.json';viii=tmp/'viii.json'
        print('[1/5] Observation-only diagnostics (including second lab)',flush=True)
        py(obs/'chevrier_extract.py','--check');py(obs/'observation_checks.py','--check')
        py(obs/'jsc_figure.py','--check')
        print('[2/5] Recompute five controls, held-out pressure/temperature/thickness and material; finite column',flush=True)
        py(model/'verify.py',obs)
        print('[3/5] Independent heat/transport, inward transport and transient oracle',flush=True)
        py(th/'test_oracle.py','-q')
        py(th/'oracle.py','--observations',obs/'hudson-runs.csv','--output',out);same(out,th/'results.json')
        py(th/'compare.py','--solver',model/'ice_front.py','--output',out);same(out,th/'cross-results.json')
        print('[4/5] Read-only VIII site replay, water/energy and geography support',flush=True)
        cmd('node',st/'extract-viii.mjs',repo,viii);same(viii,st/'viii.json')
        py(st/'finite.py',viii,out);same(out,st/'finite.json')
        py('-m','unittest','discover','-s',st,'-p','test_sites.py','-q')
        print('[5/5] Independent weights, numeric identifiability and algorithm/target leakage',flush=True)
        py('-m','unittest','discover','-s',audit,'-p','test_audit.py','-q')
        check_json(json.loads(py(audit/'check_operator.py',model,obs/'hudson-runs.csv',repo,cap=True)),json.loads((audit/'operator-results.json').read_bytes()))
        if args.hudson_pdf:
            print('[Extra] Hudson source PDF: two independent readers and same-experiment curve',flush=True)
            pdf=args.hudson_pdf.resolve();py(obs/'observations_extract.py',pdf,'--check');py(obs/'curve_extract.py',pdf,'--check')
            check_json(json.loads(py(audit/'source_check.py',pdf,obs/'hudson-runs.csv',cap=True)),json.loads((audit/'source-check.json').read_bytes()))
        if args.chevrier_pdf:
            print('[Extra] Chevrier JSC original figure markers and axes',flush=True)
            py(obs/'jsc_figure.py','--check','--pdf',args.chevrier_pdf.resolve())
        if args.map_cache:
            print('[Extra] Re-read original Q18 rasters (not required for offline local columns)',flush=True)
            py(st/'geography.py',repo,args.map_cache.resolve(),viii,out);same(out,st/'geography.json')
    for f,h in base.items():assert digest(repo/f)==h,(f,'canonical input changed')
    print('Q-20: offline numerical/observation/replay checks passed; no new canonical flux or planet state.',flush=True)
if __name__=='__main__':run()
