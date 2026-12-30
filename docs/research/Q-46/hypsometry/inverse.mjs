// Independent tiny geometry lookup from offline histogram; no runtime/UI imports.
import { readFileSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
const hist=JSON.parse(readFileSync(new URL('./histogram.json',import.meta.url)));
const result=JSON.parse(readFileSync(new URL('./results.json',import.meta.url)));
const a=hist.areaM2ByBin,z=i=>hist.heightOriginM+hist.heightStepM*i;
function level(volume){
 if(!Number.isFinite(volume)||volume<0)throw RangeError('Volume');
 let A=0,S=0;
 for(let i=0;i<a.length;i++){
  if(a[i]===0)continue;
  if(volume===0)return z(i);
  if(A && volume<=A*z(i)-S)return (volume+S)/A;
  A+=a[i];S+=z(i)*a[i];
 }
 return (volume+S)/A;
}
let max=0;for(const x of result.hypothetical)max=Math.max(max,Math.abs(level(x.waterVolumeM3)-x.levelM));
if(max>1e-8)throw Error('lookup mismatch '+max);
const start=performance.now();let y=0;
for(let i=0;i<100000;i++)y+=level(result.sphereAreaM2*(.001+(i%200)/10));
const elapsed=performance.now()-start;
console.log(JSON.stringify({scenarios:result.hypothetical.length,maxLevelAbsoluteErrorM:max,lookupCalls:100000,elapsedMsOnThisCloudNode:elapsed,histogramBytes:readFileSync(new URL('./histogram.json',import.meta.url)).length,checksum:y},null,2));
