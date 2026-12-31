#!/usr/bin/env python3
"""Evidence-driven exact numeric relief pair: same source cells/weights/counts."""
from pathlib import Path as P
import argparse,shutil,json
from instrument import H,q210,sha,pack,read,req,one,patch as instrument
FUNCS="""// Q240: internal exact pair coordinate reuse. Public Q216 fastRelief is
// unchanged as an independent oracle. The missing fine sentinel is numeric NaN
// only inside this raster; existing public null contract remains untouched.
export function pairFine(tiles,needed,xx,yy,u,v){
 const x=xx|0,y=yy|0,fx=xx-x,fy=yy-y,col=(x/1536)|0,row=(y/1536)|0,tx=x-col*1536,ty=y-row*1536,id=row*8+col;
 if(tx===1535||ty===1535||x>=12288||y>=6143){const q=sampleDetailLevel(tiles,needed,u,v);return q===null?NaN:q;}
 needed[id]++;const d=tiles[id];if(!d)return NaN;
 const k=ty*1536+tx,j=k+1536;return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[j]+(d[j+1]-d[j])*fx)*fy;
}
export function pairCoarse(tiles,needed,xx,yy,u,v){
 const x=xx|0,y=yy|0,fx=xx-x,fy=yy-y,col=(x/1536)|0,row=(y/1536)|0,tx=x-col*1536,ty=y-row*1536,id=row*4+col;
 if(tx===1535||ty===1535||x>=6144||y>=3071)return sampleRelief(tiles,needed,u,v);
 needed[id]=1;const d=tiles[id];if(!d)return 128;
 const k=ty*1536+tx,j=k+1536;return (d[k]+(d[k+1]-d[k])*fx)*(1-fy)+(d[j]+(d[j+1]-d[j])*fx)*fy;
}
"""
def fix(stage):
 p=stage/'src/globe.js';s=p.read_text()
 s=one(s,'export function project(lat,lon,b,a){',FUNCS+'export function project(lat,lon,b,a){')
 old="""   if(fineWeight>0){
    fineRequestedPixels++;
    const fine=fastRelief(fineData,fineNeeded,lu,lv,true);
    if(fine!==null){
     finePixels++;
     // At full fine level, avoid redundantly sampling the lower raster.
     residual=fineWeight>=1?fine:blendRelief(fastRelief(detailData,needed,lu,lv,false),fine,fineWeight);
    }else residual=fastRelief(detailData,needed,lu,lv,false);
   }else residual=fastRelief(detailData,needed,lu,lv,false);"""
 new="""   if(fineWeight>0){
    fineRequestedPixels++;
    // Fine dimensions are exactly 2× coarse. IEEE multiplication by 0.5
    // preserves the original product rounding for normal finite coordinates.
    // The lower polar clamp is intentionally applied again at 3071.
    const xx=((lu+1)-1)*12288,yy=clamp(lv*6144,0,6143),fine=pairFine(fineData,fineNeeded,xx,yy,lu,lv);
    if(fine===fine){
     finePixels++;
     residual=fineWeight>=1?fine:blendRelief(pairCoarse(detailData,needed,xx*.5,Math.min(3071,yy*.5),lu,lv),fine,fineWeight);
    }else residual=pairCoarse(detailData,needed,xx*.5,Math.min(3071,yy*.5),lu,lv);
   }else residual=pairCoarse(detailData,needed,((lu+1)-1)*6144,clamp(lv*3072,0,3071),lu,lv);"""
 s=one(s,old,new);p.write_text(s)
def convert(src,dest,instrumented=True):
 p,_,_=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest);ids={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink()
  if instrumented:instrument(t);d['researchSourceSha256']['Q-240/instrument.py']=sha((H/'instrument.py').read_bytes())
  fix(t);d['files']=q210.inv(t);d['researchSourceSha256']['Q-240/candidate.py']=sha((H/'candidate.py').read_bytes());b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[old]=new
 a=[ids[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}));_,ds,inv=q210.validate_store(dest)
 return {'ids':ids,'pointer':read(dest/'active.json'),'descriptors':ds,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--untraced',action='store_true');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,not x.untraced),indent=2))
