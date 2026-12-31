/** Display buffer only: no feedback to water amounts or solver. */
export function raster(final,area){
 if(!(final instanceof Float64Array)||!(area instanceof Float64Array)||final.length!==area.length)throw Error('preview shape');
 const rgba=new Uint8ClampedArray(4*final.length);
 for(let i=0;i<final.length;i++){
  const depth=final[i]/area[i];
  if(!Number.isFinite(depth)||depth<0||!(area[i]>0))throw Error('preview input');
  const intensity=Math.min(255,Math.floor(255*Math.log1p(depth)/Math.log(2)));
  rgba[4*i]=Math.floor(intensity/4);
  rgba[4*i+1]=Math.floor(intensity*.7);
  rgba[4*i+2]=intensity;
  rgba[4*i+3]=depth>0?255:0;
 }
 return rgba;
}
