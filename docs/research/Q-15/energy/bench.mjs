// Amortized cost and memory for 1000 distinct columns, 40 rays/day, n=8.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';
import {prepareDailyVerticalSW} from './vertical.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),f=[process.env.Q13_SOLAR,path.join(here,'../../Q-13/solar/solar.mjs'),path.join(here,'../mars-live-q14/docs/research/Q-13/solar/solar.mjs')].find(x=>x&&fs.existsSync(x));
if(!f)throw Error('Provide Q13_SOLAR (solar.mjs)');const {prepareGeometry}=await import(pathToFileURL(f));
const saved=[],M=1000;global.gc?.();const before=process.memoryUsage(),start=performance.now();let rays=0;
for(let i=0;i<M;i++){const prepared=prepareGeometry({u:-.45+(i%36)/36*.1,v:-.4+(i%36)/36*.1},.4*Math.sin(i/50));rays+=prepared.length;
 saved.push(prepareDailyVerticalSW({prepared,Snormal:586.2,layers:[{tauVis:.05+.00051*i,omega:.93,g:.65},{tauVis:.04+.00073*i,omega:.93,g:.65}]}));}
const prepMs=performance.now()-start;global.gc?.();const retained=process.memoryUsage(),a=performance.now();let checksum=0;for(let i=0;i<20;i++)for(const f of saved)checksum+=f(mu=>({albedoDirect:.2+.1*(1-mu),albedoDiffuse:.25})).reflected;
console.log(JSON.stringify({node:process.version,columns:M,rays,prepMs,msPerRay:prepMs/rays,replayCalls:20*M,replayMs:performance.now()-a,checksum,
 compactDailyBytesFor40RaysAnd2Layers:(40*(2+3+2)+3+2)*8,retainedHeapDelta:retained.heapUsed-before.heapUsed,retainedArrayBuffersDelta:retained.arrayBuffers-before.arrayBuffers,retainedRSSDelta:retained.rss-before.rss,
 disclaimer:'wall time and RSS depend on machine and concurrent jobs; includes phase and layer cache initialization; not deterministic fixture'},null,2));
