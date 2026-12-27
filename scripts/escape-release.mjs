// Legacy hypothetical transition control; not the canonical genesis revision. Never publishes.
import {readFileSync,writeFileSync,renameSync} from 'node:fs';
import {pathToFileURL} from 'node:url';
import {createObservationClock,MAX_MODEL_AGE_MS} from '../src/observation-clock.js';
const DAY=86400000;
export function selectEscapeBoundary(clock,utcNow,leadMs){
 if(!Number.isSafeInteger(utcNow)||!Number.isSafeInteger(leadMs)||leadMs<0)throw Error('Invalid real UTC or deployment margin');
 const model=clock.modelAtUtc(utcNow+leadMs),fromDay=Math.max(2,Math.floor((model-clock.epoch)/DAY)+1);
 if(fromDay*DAY>MAX_MODEL_AGE_MS)throw Error('No future complete model day');
 return {fromDay,utc:clock.firstUtc(clock.epoch+fromDay*DAY)};
}
export function checkEscapeBoundary(spec,clock,utcNow,leadMs,baseline){
 if(JSON.stringify({...spec,chapters:spec.chapters.slice(0,-1)})!==JSON.stringify(baseline))
  throw Error('Previously published world or chapters were modified');
 const chapter=spec.chapters.at(-1),prev=spec.chapters.at(-2);
 if(chapter.id!=='selective-escape'||chapter.engine!=='climate-v6'||prev.engine!=='climate-v5'||chapter.heat!==prev.heat||
    chapter.volatiles!==prev.volatiles||!Number.isSafeInteger(chapter.fromDay)||chapter.fromDay<=prev.fromDay)
  throw Error('Invalid species-only transition');
 if(!Number.isSafeInteger(utcNow)||!Number.isSafeInteger(leadMs)||leadMs<0)throw Error('Invalid release clock');
 const utc=clock.firstUtc(clock.epoch+chapter.fromDay*DAY);
 if(utc<=utcNow+leadMs)throw Error('Срок активации уже прошёл или для публикации не осталось запаса. Не публиковать.');
 return {fromDay:chapter.fromDay,utc};
}
function run(){
 const mode=process.argv[2]??'--check',margin=Number(process.argv[3]??5)*60000;
 if(!['--check','--prepare','--retarget-unpublished'].includes(mode))throw Error('Usage: --check | --prepare | --retarget-unpublished [leadMinutes]');
 const worldFile=new URL('../data/world.json',import.meta.url),read=u=>JSON.parse(readFileSync(u,'utf8')),spec=read(worldFile);
 if(spec.historyRevision==='resolved-genesis-v1')throw Error('Canonical VI genesis already authorized; no future cutover to schedule.');
 const baseline=read(new URL('../tests/pre-energy-world.json',import.meta.url)),utcNow=Date.now();
 const policy=read(new URL('../data/observation-clock.json',import.meta.url)),clock=createObservationClock(Date.parse(spec.epoch),policy);
 if(mode!=='--check'){
  // Retarget ONLY a staged, unpublished candidate. An installed historical cut
  // is never moved, even if a future invocation of --check naturally fails.
  const source=mode==='--prepare'?spec:{...spec,chapters:spec.chapters.slice(0,-1)};
  if(mode==='--retarget-unpublished'&&spec.chapters.at(-1)?.id!=='selective-escape')throw Error('No staged candidate');
  if(JSON.stringify(source)!==JSON.stringify(baseline))throw Error('Release differs from the published pre-VI world');
  const {fromDay}=selectEscapeBoundary(clock,utcNow,margin);
  const c={...source.chapters.at(-1),id:'selective-escape',engine:'climate-v6',fromDay};
  spec.chapters=[...source.chapters,c];checkEscapeBoundary(spec,clock,utcNow,margin,baseline);
  const tmp=new URL('../data/.world.escape.tmp',import.meta.url);writeFileSync(tmp,JSON.stringify(spec,null,2)+'\n');renameSync(tmp,worldFile);
 }
 const {fromDay,utc}=checkEscapeBoundary(spec,clock,utcNow,margin,baseline);
 console.log(JSON.stringify({fromDay,displayDay:fromDay+1,firstUtc:new Date(utc).toISOString(),checkedUtc:new Date(utcNow).toISOString(),minutesLeft:(utc-utcNow)/60000,rate:clock.rateAtModel(clock.epoch+fromDay*DAY)}));
}
if(process.argv[1]&&pathToFileURL(process.argv[1]).href===import.meta.url)run();
