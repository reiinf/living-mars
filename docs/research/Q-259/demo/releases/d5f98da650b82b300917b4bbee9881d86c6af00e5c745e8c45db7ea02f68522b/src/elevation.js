import {verifiedRootAsset} from './resource-cache.mjs';
// Actual coarse NASA MGS MOLA MEGDR height grid. See README for the original
// signed big-endian source, coordinate convention and reproducible resampling.
export const HEIGHT_W=720, HEIGHT_H=360, HEIGHT_STEP=125, HEIGHT_ZERO=-10000;
const wrap=(v,m)=>((v%m)+m)%m,clamp=(v,l,h)=>Math.max(l,Math.min(h,v));
export function heightAt(grid,lat,lon){
 if(!grid||grid.length!==HEIGHT_W*HEIGHT_H)return null;
 const u=wrap(lon+180,360)/360*HEIGHT_W-.5,v=clamp((90-clamp(lat,-90,90))/180*HEIGHT_H-.5,0,HEIGHT_H-1);
 const x=Math.floor(u),y=Math.floor(v),fx=u-x,fy=v-y,x0=wrap(x,HEIGHT_W),x1=wrap(x+1,HEIGHT_W),y1=Math.min(HEIGHT_H-1,y+1);
 const a=grid[y*HEIGHT_W+x0],b=grid[y*HEIGHT_W+x1],c=grid[y1*HEIGHT_W+x0],d=grid[y1*HEIGHT_W+x1];
 return HEIGHT_ZERO+HEIGHT_STEP*((a+(b-a)*fx)*(1-fy)+(c+(d-c)*fx)*fy);
}
export const HEIGHT_STOPS=Object.freeze([
 [-8000,[37,63,112]],[-4000,[59,131,164]],[0,[151,184,139]],[4000,[211,177,96]],
 [8000,[211,121,73]],[16000,[234,198,154]],[21000,[255,246,225]]
]);
export function heightColor(value){
 if(!Number.isFinite(value))return [105,108,97];
 if(value<=HEIGHT_STOPS[0][0])return HEIGHT_STOPS[0][1].slice();
 for(let i=1;i<HEIGHT_STOPS.length;i++){
  const [v,c]=HEIGHT_STOPS[i];if(value<=v){const [prev,base]=HEIGHT_STOPS[i-1],f=(value-prev)/(v-prev);return base.map((n,j)=>Math.round(n+(c[j]-n)*f));}
 }
 return HEIGHT_STOPS.at(-1)[1].slice();
}
export async function fetchHeight(){
 const r=await verifiedRootAsset('../../../../../../assets/mola-height.bin');const data=new Uint8Array(await r.arrayBuffer());
 if(data.length!==HEIGHT_W*HEIGHT_H)throw Error('Неверные размеры MOLA');return data;
}
