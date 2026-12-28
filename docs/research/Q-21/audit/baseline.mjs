import {createHash} from 'node:crypto';
import {readFileSync as read, writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {performance} from 'node:perf_hooks';
const dir=resolve(process.argv[2]||'mars-live-q20');
const grab=async p=>await import(pathToFileURL(resolve(dir,p)));
const {createWorld,DAY}=await grab('src/world.js');
const {createObservationClock}=await grab('src/observation-clock.js');
const {createIntervalObserver}=await grab('src/observation-window.js');
const {compareObservations}=await grab('src/comparison.js');
const {createKnownJournal}=await grab('src/journal-navigation.js');
const {createSurfaceHistory}=await grab('src/surface-observer.js');
const worldSource=read(resolve(dir,'data/world.json'),'utf8'),clockSource=read(resolve(dir,'data/observation-clock.json'),'utf8');
const spec=JSON.parse(worldSource),clk=JSON.parse(clockSource),world=createWorld(spec),epoch=world.epoch,clock=createObservationClock(epoch,clk);
export const hash=o=>createHash('sha256').update(JSON.stringify(o,(_key,v)=>v===undefined?'[undefined]':typeof v==='number'&&!Number.isFinite(v)?'['+v+']':Object.is(v,-0)?'[-0]':v)).digest('hex');
const ms=d=>epoch+d*DAY;
const days=[36525,0,-1,.00001,1/86400000,.375,1-1/86400000,1,1.25,43,43.25,44,47,63.125,64,127-1/86400000,127,127.5,128-1/86400000,128,128+1/86400000,128.5,129,179,255,255.375,256,256.75,365.5,384,1000,1000.27,1023,1024,1024.5,1585,36520.75,36524,36524.999,36526];
let rng=0x10002000;
for(let i=0;i<96;i++){rng=(Math.imul(rng,1664525)+1013904223)>>>0;days.push(Math.floor(36525*rng/2**32)*.99991+i/100);}
const t0=performance.now(),far=world.sample(ms(36525)),t1=performance.now(),journal=createKnownJournal(world),interval=createIntervalObserver(world,clock),surface=createSurfaceHistory(world);
const output={head:'480cb8af97021f72783ec83c651c8dc3b34334a1',input:[hash(spec),hash(clk)],samples:{},intervals:{},surface:{},comparisons:{},notes:{}};
for(const day of days){const x=world.sample(ms(day));output.samples[day]=hash(x);if(x.notes.some(n=>n.day>x.day))throw Error('future note');if(x.living!==0)throw Error('life source');}
for(const day of [0,.5,20,128,128.75,256.125,365,1000.125,36525]){
 const t=ms(day),x=world.sample(t),y=world.sample(epoch);
 output.intervals[day]=hash(interval(t,clock.firstUtc(t),{selectedSnapshot:x}));
 output.surface[day]=hash([0,1,2].map(i=>surface(t,x,i)));
 output.comparisons[day]=hash(compareObservations(y,epoch,x,clock.asOfUtc(t)));
 output.notes[day]=hash(journal(t,x));
}
output.farMilestones=far.notes.map(n=>[n.day,n.key]);
const json=JSON.stringify(output,null,2)+'\n';if(process.argv[3])writeFileSync(process.argv[3],json);else console.log(json);
console.error('days',days.length,'far cold ms',(t1-t0).toFixed(2),'total ms',(performance.now()-t0).toFixed(2),'heap MiB',(process.memoryUsage().heapUsed/2**20).toFixed(2));
