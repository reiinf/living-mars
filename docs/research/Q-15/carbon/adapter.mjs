import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {project,prepareGeometry,prepareDailySW} from './solver.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),src=[path.join(here,'../energy/vertical.mjs'),path.join(here,'../mars-q15-energy/vertical.mjs')].find(x=>fs.existsSync(x));
if(!src)throw Error('Missing vertical SW peer module');
const {prepareDailyVerticalSW}=await import(pathToFileURL(src).href);
export const sourceSHA=createHash('sha256').update(fs.readFileSync(src)).digest('hex');
export const makePrepareReference=({nStreams=8,seedRatio=.004,beamMode='table'}={})=>params=>{
 const prepared=prepareGeometry(params.band,params.declinationRad);
 return prepareDailyVerticalSW({...params,prepared,nStreams,seedRatio,beamMode});
};
const zero=n=>({incoming:0,surfaceAbsorbed:0,reflected:0,directAtGround:0,diffuseAtGround:0,layerAbsorbed:Array(n).fill(0),residual:0,fallbackIncoming:0});
function combine(good,bad,n){return A=>{
 const a=good?good(A):zero(n),b=bad?bad(A):zero(n),r={};
 for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])r[k]=a[k]+b[k];
 r.layerAbsorbed=a.layerAbsorbed.map((v,i)=>v+b.layerAbsorbed[i]);r.fallbackIncoming=b.incoming;
 r.residual=r.incoming-r.surfaceAbsorbed-r.reflected-r.layerAbsorbed.reduce((a,b)=>a+b,0);
 if(r.layerAbsorbed.some(v=>!Number.isFinite(v)||v< -1e-10*Math.max(1,r.incoming))||Math.abs(r.residual)>1e-9*Math.max(1,r.incoming))throw Error('integrated solar operator fails');
 return r;
};}
// Use the peer's compact exact adding response, with the old Q13 operator for
// near-horizon rays BELOW the independent heldout minimum μ=.01. This is not
// a pressure extrapolation, neither hidden new heating nor a tuned transition.
export function makePrepare({nStreams=8,seedRatio=.004,beamMode='table',minMu=.01}={}){
 return params=>{
  const n=params.layers?.length??0,geom=prepareGeometry(params.band,params.declinationRad);
  if(params.Snormal===0||params.normalizeTo===0)return ()=>zero(n);
  const good=geom.filter(r=>r.mu>=minMu),bad=geom.filter(r=>r.mu<minMu);
  if(!geom.length){if(params.normalizeTo>0)throw Error('sunlit forcing in geometric polar night');return ()=>zero(n);}
  const w=r=>r.reduce((a,b)=>a+b.weight*b.mu,0),u=w(good),v=w(bad),sum=u+v;
  const x=params.normalizeTo===undefined?undefined:params.normalizeTo*u/sum;
  const y=params.normalizeTo===undefined?undefined:params.normalizeTo*v/sum;
  const gp=good.length?prepareDailyVerticalSW({...params,prepared:good,normalizeTo:x,nStreams,seedRatio,beamMode}):null;
  const bp=bad.length?prepareDailySW({...params,prepared:bad,normalizeTo:y}):null;
  return combine(gp,bp,n);
 };
}
