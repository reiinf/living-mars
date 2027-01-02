"""Rebuild exact bundles and inspect transitive source graph, not network alone."""
import sys,json,hashlib,subprocess,pathlib
P=pathlib.Path
site,build,esbuild,out=map(P,sys.argv[1:]);p=json.loads((build/'release/prime-pointer.json').read_text())
s=site/'docs/research/Q-308/view/src';w=site/'docs/research/Q-295'/p['release']/'src';out.mkdir()
def check(base,entry,bundle,label):
 dst=out/(label+'.js');meta=out/(label+'.json')
 subprocess.run([str(esbuild),str(base/entry),'--bundle','--format=esm','--target=es2022','--minify','--outfile='+str(dst),'--metafile='+str(meta)],check=True)
 assert dst.read_bytes()==(base/bundle).read_bytes(),'exact bundle rebuild mismatch'
 m=json.loads(meta.read_text());names=sorted(P(k).name for k in m['inputs'])
 forbidden={'world.js','checkpoint-cache.js','checkpoint-schema.js','water-replay.js','hydrology-coupled-replay.js','hydrology-coupled.js','hydrology.js','geochemistry.js','atmosphere.js','climate.js','airclimate.js','hydroclimate.js','long-cycle-coupled.js','long-cycle-hydrothermal.js','long-cycle-chemistry.js','long-cycle-climate.js'}
 assert not set(names)&forbidden,'solver graph present'
 return dict(bundleSHA=hashlib.sha256(dst.read_bytes()).hexdigest(),inputCount=len(names),inputs=names)
a=check(s,'app.js','app.bundle.js','app');b=check(w,'history-worker.mjs','history-worker.bundle.js','worker');assert set(b['inputs'])=={'graph-codec.mjs','history-worker.mjs','transport-pin.mjs'}
res=dict(status='PASS',scope='actual bundled dependency graph; presentation arithmetic permitted',app=a,worker=b)
(out/'receipt.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
