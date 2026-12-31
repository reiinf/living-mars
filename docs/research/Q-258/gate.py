#!/usr/bin/env python3
"""Narrow exact demand scan to the actual omitted-fine moving preview tier transition."""
from pathlib import Path as P
import shutil,json,sys
from patch import H,q210,read,sha,pack,one,req
src,dest=map(P,sys.argv[1:]);p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
for old in p['retained']:
 t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink()
 f=t/'src/preview-raster.js';s=f.read_text()
 # Keep the original Q252 hot function body byte-equivalent (apart from
 # function name). Both paths close over the SAME arrays/tiles; no renderer,
 # cache or geometry copy. Only gated full jobs enter the planned function.
 a=s.index(' function render(input,onDemand=null,resume=false){');b=s.index(' return {sync,render,memory};',a)
 planned=s[a:b];original=one(planned,'function render(input,onDemand=null,resume=false)','function renderOriginal(input)')
 original=one(original,"if(input.final&&!resume){geom=null;buffer=null;geoKey=shapeKey='';}","if(input.final){geom=null;buffer=null;geoKey=shapeKey='';}")
 x=original.index(' if(input.final&&!resume&&onDemand){');y=original.index(' const rasterStart=',x);z=original.index('\n',y)
 original=original[:x]+original[z+1:]
 original=one(original,"'q246:worker-raster',{start:rasterStart,end:rasterTime}","'q246:worker-raster',{start:geometryTime,end:rasterTime}")
 original=one(original,'rasterMs:rasterTime-rasterStart','rasterMs:rasterTime-geometryTime')
 planned=one(planned,'function render(input,onDemand=null,resume=false)','function renderPlanned(input,onDemand=null,resume=false)')
 s=s[:a]+original+planned+" function render(input,onDemand=null,resume=false){return input.final&&input.prefetch?renderPlanned(input,onDemand,resume):renderOriginal(input);}\n"+s[b:]
 s=one(s,"const f=raster.render(x.input,plan=>plan.missing>0&&plan.missing<=2&&plan.loaded+plan.missing<=8);","const f=x.input.final&&x.input.prefetch?raster.render(x.input,plan=>plan.missing>0&&plan.missing<=2&&plan.loaded+plan.missing<=8):raster.render(x.input);")
 f.write_text(s)
 f=t/'src/preview-controller.js';s=f.read_text();s=one(s,'demandReceived:0,','gatedFinals:0,demandReceived:0,');s=one(s,"if(!active?.input.final||active.awaiting","if(!active?.input.final||!active.input.prefetch||active.awaiting");s=one(s,'if(input.final)stats.finalSubmitted++;','if(input.final){stats.finalSubmitted++;if(input.prefetch)stats.gatedFinals++;}');f.write_text(s)
 f=t/'src/globe.js';s=f.read_text();s=one(s,'const input={final:true,w,h,width,height,dpr,screenR,r,','''// Exact plan only for the observed tier transition. The previous
  // actually PAINTED interactive frame omitted fine sampling completely.
  // If it already requested fine pixels, preserve Q252 fast final path
  // rather than adding a redundant full-mask scan (measured mobile cost).
  const prefetch=canvas.dataset.renderMode==='interactive'&&Number(canvas.dataset.detailFineWeight||0)===0&&fineBlend(r)>0;
  const input={final:true,prefetch,w,h,width,height,dpr,screenR,r,''');f.write_text(s)
 d['researchSourceSha256']['Q-258/gate.py']=sha((H/'gate.py').read_bytes());d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
print(json.dumps({'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'files':len(inv)},indent=2))
