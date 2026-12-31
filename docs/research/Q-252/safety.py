#!/usr/bin/env python3
"""Separately verified fail-closed deferred commit hardening; does not alter paired benchmark source."""
from pathlib import Path as P
import shutil,json,sys
from patch import H,q210,read,sha,pack,one,req
src,dest=map(P,sys.argv[1:]);p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
for old in p['retained']:
 t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink()
 f=t/'src/preview-controller.js';s=f.read_text()
 s=one(s,"!(x.pixels instanceof ArrayBuffer)||!(x.needed instanceof Uint8Array)","!(x.pixels instanceof ArrayBuffer)||(active.input.final&&x.pixels.byteLength!==active.input.w*active.input.h*4)||!(x.needed instanceof Uint8Array)")
 f.write_text(s)
 f=t/'src/globe.js';s=f.read_text()
 s=one(s,"paintWorker(result,input,latency);previewController.recordFinalCommit();trimLater();\n    return true;","""try{paintWorker(result,input,latency);previewController.recordFinalCommit();trimLater();return true;}
    catch{
     // If Canvas/UI commit itself failed, fall through to original full main
     // draw in this SAME rAF callback. No partial image is presented.
     previewController.recordFinalCancel();previewController.terminate('final commit fault');promotionFailed=true;dirty=true;return false;
    }""")
 f.write_text(s)
 d['researchSourceSha256']['Q-252/safety.py']=sha((H/'safety.py').read_bytes());d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1],'retained':a}));_,ds,inv=q210.validate_store(dest)
print(json.dumps({'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'files':len(inv)},indent=2))
