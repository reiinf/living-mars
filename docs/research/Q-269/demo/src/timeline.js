// Read-only observer clock. This module owns only the viewing cursor,
// never the simulation, epoch, chapters, or persistent state.
import {DAY,clamp} from './static-constants.js';
export const PLAYBACK_SPEEDS=[.5,1,2,4];
export const ARCHIVE_PLAY_MS=18_000;
export function createTimeline(epoch,coverageEnd){
 if(!Number.isFinite(epoch))throw Error('Некорректная эпоха');
 let mode='live',selected=epoch,playing=false,speed=1,lastPerf=0,velocity=0;
 const actual=now=>Math.max(epoch,Math.min(coverageEnd,Number.isFinite(now)?now:epoch));
 const bound=now=>actual(now);
 function advance(now,perf){
  const limit=bound(now);
  if(mode==='live'){selected=actual(now);return;}
  if(playing){
   const dt=Math.max(0,perf-lastPerf);selected+=dt*velocity*speed;lastPerf=perf;
   if(selected>=limit){mode='archive';playing=false;selected=limit;}
  }
  selected=clamp(selected,epoch,limit);
 }
 function view(now,perf=0){
  advance(now,perf);
  const end=bound(now),age=selected-epoch,total=end-epoch;
  return {mode,playing,speed,ms:selected,age,total,day:Math.floor(age/DAY),
   lastDay:Math.floor(total/DAY),progress:total?age/total:0};
 }
 function seek(ms,now){playing=false;mode='archive';selected=clamp(Number.isFinite(ms)?ms:epoch,epoch,bound(now));}
 // The range's interior is displayed in whole seconds, but its right endpoint
 // means the current instant, not the preceding truncated whole second.
 // Use its displayed maximum even if time ticked since the range was painted.
 function seekSeconds(seconds,displayedMax,now){
  const atEnd=Number.isFinite(seconds)&&Number.isFinite(displayedMax)&&displayedMax>0&&seconds>=displayedMax;
  seek(atEnd?bound(now):epoch+seconds*1000,now);
 }
 function live(now){playing=false;mode='live';selected=actual(now);}
 function play(now,perf){
  advance(now,perf);const end=bound(now);if(end<=epoch)return;
  if(mode==='live'||selected>=end-1)selected=epoch;
  mode='archive';playing=true;lastPerf=perf;velocity=(end-epoch)/ARCHIVE_PLAY_MS;
 }
 function pause(now,perf){advance(now,perf);playing=false;}
 function setSpeed(v,now,perf){advance(now,perf);if(PLAYBACK_SPEEDS.includes(v))speed=v;}
 function stepDay(direction,now,perf){
  advance(now,perf);const age=(selected-epoch)/DAY,base=Math.floor(age);
  const d=direction<0?(age-base>1e-8?base:base-1):base+1;
  seek(epoch+d*DAY,now);
 }
 function jumpDay(day,now){if(!Number.isFinite(day))return;seek(epoch+Math.trunc(day)*DAY,now);}
 return {setCoverage(end){if(!Number.isSafeInteger(end)||end<epoch)throw Error('Неверное покрытие');coverageEnd=end;},view,seek,seekSeconds,live,play,pause,setSpeed,stepDay,jumpDay};
}
