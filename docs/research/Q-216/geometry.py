#!/usr/bin/env python3
"""Independent candidate for symmetric geometry. Only disposable stage."""
from pathlib import Path
import sys
old=''' for(let yy=Math.max(0,Math.floor(h/2-r));yy<Math.min(h,Math.ceil(h/2+r));yy++){
 const y=(h/2-yy-.5)/r;if(Math.abs(y)>=1)continue;const half=r*Math.sqrt(1-y*y);
 for(let xx=Math.max(0,Math.floor(w/2-half));xx<Math.min(w,Math.ceil(w/2+half));xx++){
   const x=(xx+.5-w/2)/r,rr=x*x+y*y;if(rr>=1)continue;const z=Math.sqrt(1-rr),lat=Math.asin(clamp(y*ct+z*st,-1,1));
   idx[count]=(yy*w+xx)*4;vs[count]=.5-lat/Math.PI;rows[count]=clamp(Math.floor(vs[count]*mh),0,mh-1)*mw;us[count]=(.5+Math.atan2(x,z*ct-y*st)/T)*mw;
   nx[count]=x;ny[count]=y;nz[count]=z;rim[count]=Math.pow(1-z,3.8);
   buffer.data[idx[count]+3]=clamp((1-Math.sqrt(rr))*r*255,0,255);count++;
 }}'''
new=''' for(let yy=Math.max(0,Math.floor(h/2-r));yy<Math.min(h,Math.ceil(h/2+r));yy++){
 const y=(h/2-yy-.5)/r;if(Math.abs(y)>=1)continue;const half=r*Math.sqrt(1-y*y);
 let first=Math.max(0,Math.floor(w/2-half)),last=Math.min(w,Math.ceil(w/2+half))-1;
 // Strip at most the raster boundary pixels, preserving the original strict rr<1 rule.
 while(first<=last){const x=(first+.5-w/2)/r;if(x*x+y*y<1)break;first++;}
 while(last>=first){const x=(last+.5-w/2)/r;if(x*x+y*y<1)break;last--;}
 if(first>last)continue;
 const start=count,length=last-first+1,symmetric=first+last===w-1;
 const leftEnd=symmetric?Math.floor((w-1)/2):last;
 for(let xx=first;xx<=leftEnd;xx++){
   const x=(xx+.5-w/2)/r,rr=x*x+y*y,z=Math.sqrt(1-rr),lat=Math.asin(clamp(y*ct+z*st,-1,1)),a=Math.atan2(x,z*ct-y*st)/T,
    i=start+xx-first,j=start+(w-1-xx)-first,rimv=Math.pow(1-z,3.8),alpha=clamp((1-Math.sqrt(rr))*r*255,0,255);
   idx[i]=(yy*w+xx)*4;vs[i]=.5-lat/Math.PI;rows[i]=clamp(Math.floor(vs[i]*mh),0,mh-1)*mw;us[i]=(.5+a)*mw;
   nx[i]=x;ny[i]=y;nz[i]=z;rim[i]=rimv;buffer.data[idx[i]+3]=alpha;
   // x and -x have identical z, latitude, alpha and rim. Preserve row-major
   // array indexing so render order, cache counts, texture and outline stay exact.
   if(symmetric&&j!==i){idx[j]=(yy*w+w-1-xx)*4;vs[j]=vs[i];rows[j]=rows[i];us[j]=(.5-a)*mw;
    nx[j]=-x;ny[j]=y;nz[j]=z;rim[j]=rimv;buffer.data[idx[j]+3]=alpha;}
 }
 count+=length;
 }'''
def patch(path):
 p=Path(path)/'src/globe.js';s=p.read_text();assert s.count(old)==1;s=s.replace(old,new);p.write_text(s)
if __name__=='__main__':
 if sys.argv[1]=='--dump':
  import json;print(json.dumps({'old':old,'new':new}))
 else:patch(sys.argv[1])
