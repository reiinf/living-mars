
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {modern} from './run.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),p=[path.resolve(here,'../dust/observed-dust.json'),path.resolve(here,'../mars-q12-dust/observed-dust.json')].find(x=>fs.existsSync(x));
const raw=fs.readFileSync(p),source=JSON.parse(raw),maps=source.maps.slice().sort((a,b)=>a.ls-b.ls);
export function observedOptics({fallback=.5,maxGap=30,maxNearest=10}={}){
 let known=0,total=0;const stat={};
 const dup=[...maps.map(m=>({...m,ls:m.ls-360})),...maps,...maps.map(m=>({...m,ls:m.ls+360}))];
 const fn=({ls,lat})=>{
  const i=Math.max(0,Math.min(35,Math.floor((lat+90)/5))),L=maps[0].ls;let j=dup.findIndex(m=>m.ls>=ls);if(j<1)throw Error('Ls wrap');const a=dup[j-1],b=dup[j];
  const va=a.bands[i].usableMeanTauVisLocal,vb=b.bands[i].usableMeanTauVisLocal;let val=null;
  if(va!==null&&vb!==null&&b.ls-a.ls<=maxGap){val=va+(vb-va)*(ls-a.ls)/(b.ls-a.ls);}
  else if(va!==null&&ls-a.ls<=maxNearest)val=va;else if(vb!==null&&b.ls-ls<=maxNearest)val=vb;
  const w=(Math.sin((source.latBandEdges[i+1])*Math.PI/180)-Math.sin(source.latBandEdges[i]*Math.PI/180))/2;
  total+=w;if(val!==null)known+=w;
  const vis=val??fallback;
  return {dust:{vis,ir:1.66*vis/2.6,ssa:.93,g:.65,weights:[.5,.5]}};
 };
 return {fn,coverage:()=>known/total};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const o=observedOptics(),result=modern({legacySW:null,optics:o.fn,opticsTag:'MY26 selected measured τvis at local surface, only supported interpolation max30° or nearest10°; explicitly assumed .5 elsewhere; repeated orbit forcing'},path.join(here,'observedOptics.csv'));
 console.log(JSON.stringify({source:{sha256:createHash('sha256').update(raw).digest('hex'),doi:source.datasetDOI,maps:maps.length,forcedAreaTime:o.coverage(),fallback:.5},result},null,2));
}

