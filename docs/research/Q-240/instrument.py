#!/usr/bin/env python3
"""Read-only timing marks on disposable exact Q234 preview. No physical computation."""
from pathlib import Path as P
import shutil,json,importlib.util,argparse
H=P(__file__).resolve().parent
def mod(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q234=mod('q234',H.parent/'Q-234/patch.py');q210=q234.q210;sha=q210.sha;pack=q210.pack;read=q210.read;req=q210.req
def one(t,a,b):
 req(t.count(a)==1,'Q240 patch anchor '+a[:120]);return t.replace(a,b)
helper="""function q240Measure(name,start,end=performance.now()){performance.measure('q240:'+name,{start,end});}
function q240Sync(name,fn){const t=performance.now();try{return fn();}finally{q240Measure(name,t);}}
"""
def patch(stage,fix=False):
 src=stage/'src'
 p=src/'globe.js';t=p.read_text()
 # Existing Q216 phase boundaries. Timing marks conditional during measured pan.
 t=one(t,"adapt(duration,width,height,w,h,preview);","""adapt(duration,width,height,w,h,preview);
 if(window.q240Tracing){for(const [name,start,end] of [['globe-total',began,performance.now()],['globe-geometry',began,geometryTime],['globe-raster',geometryTime,rasterTime],['globe-ui',rasterTime,uiTime],['globe-blit',uiTime,blitTime]])performance.measure('q240:'+name,{start,end});}""")
 p.write_text(t)
 p=src/'app.js';t=p.read_text()
 t=helper+t
 t=one(t,'function renderState(v){','function renderState(v){\n const q240StateStart=performance.now();')
 t=one(t,'retainDockAnchor(anchor);return s;',"retainDockAnchor(anchor);q240Measure('render-state',q240StateStart);return s;")
 t=one(t,'surfaceObserverUI?.sync(s,site,i,v);',"q240Sync('surface-chart',()=>surfaceObserverUI?.sync(s,site,i,v));")
 t=one(t,'intervalUI?.sync(v.ms,s,v.mode);',"q240Sync('interval-chart',()=>intervalUI?.sync(v.ms,s,v.mode));")
 t=one(t,'comparison?.sync(v.ms);',"q240Sync('comparison-chart',()=>comparison?.sync(v.ms));")
 t=one(t,'renderHydrology(s,v);globe?.setClimate',"q240Sync('hydrology-ui',()=>renderHydrology(s,v));globe?.setClimate")
 t=one(t,'renderAtmosphere(s,v);q240Sync',"q240Sync('atmosphere-ui',()=>renderAtmosphere(s,v));q240Sync")
 t=one(t,"window.q217Swap=async function(next,signal){","window.q217Swap=async function(next,signal){\n  const q240SwapStart=performance.now();")
 t=one(t,"}finally{swapPreparing=false;}","}finally{swapPreparing=false;q240Measure('package-prepare',q240SwapStart);}")
 p.write_text(t)
 p=src/'playback.mjs';t=helper+p.read_text()
 t=one(t,"export async function decodeChunk(bytes,d,tier,m,signal){","export async function decodeChunk(bytes,d,tier,m,signal){\n const q240Open=performance.now();")
 t=one(t,"const x=parse(raw);require(obj(x)&&x.schema===","q240Measure('snapshot-io-sha-gzip',q240Open);const q240Verify=performance.now();const x=parse(raw);require(obj(x)&&x.schema===")
 t=one(t,"return deepFreeze(x.records)","const result=deepFreeze(x.records);q240Measure('snapshot-verify-js',q240Verify);return result")
 t=one(t,"for(const z of cache.values())compareOverlap(v,z);for(const z of staged.values())compareOverlap(v,z);","q240Sync('snapshot-overlap',()=>{for(const z of cache.values())compareOverlap(v,z);for(const z of staged.values())compareOverlap(v,z);});")
 p.write_text(t)
 p=src/'rollup-reader.mjs';t=helper+p.read_text()
 t=one(t,"const compressed=await fetchBounded(fetcher,u,MAX,d.bytes);","const q240Open=performance.now();const compressed=await fetchBounded(fetcher,u,MAX,d.bytes);")
 t=one(t,"const b=parse(raw);must(b.schema===","q240Measure('rollup-io-sha-gzip',q240Open);const q240Verify=performance.now();const b=parse(raw);must(b.schema===")
 t=one(t,"rows=b.rows;while(cache.size>=2)","q240Measure('rollup-verify-js',q240Verify);rows=b.rows;while(cache.size>=2)")
 p.write_text(t)
 p=src/'detail-lod.js';t=helper+p.read_text()
 t=one(t,"decodeProfile.decodeMs+=performance.now()-t;","decodeProfile.decodeMs+=performance.now()-t;q240Measure('tile-loader',t);")
 p.write_text(t)
 p=src/'detail-worker.js';t=p.read_text()
 t=one(t,"bitmap=await createImageBitmap(blob);","const q240Decode=performance.now();bitmap=await createImageBitmap(blob);performance.measure('q240:tile-bitmap',{start:q240Decode,end:performance.now()});const q240Gray=performance.now();")
 t=one(t,"self.postMessage({id,ok:true,buffer:gray.buffer}","performance.measure('q240:tile-gray',{start:q240Gray,end:performance.now()});self.postMessage({id,ok:true,buffer:gray.buffer}")
 p.write_text(t)
 # Optional evidence-based fix defined separately only after baseline observations.
 if fix:raise AssertionError('no speculative fix selected')
def convert(src,dest,fix=False):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink();patch(t,fix)
  d['files']=q210.inv(t);d['researchSourceSha256']['Q-240/instrument.py']=sha((H/'instrument.py').read_bytes());b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
 return {'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--fix',action='store_true');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,x.fix),indent=2))
