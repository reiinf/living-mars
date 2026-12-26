// Presentation of saved observations. No changes to simulation notes, clocks or daily steps.
import {DAY} from './world.js';

export function journalForSnapshot(sample,epoch,selectedMs){
 const entries=[];
 for(const raw of [...sample.notes].reverse()){
  const when=epoch+raw.day*DAY;
  if(when>selectedMs)continue;
  const text=raw.key==='pressure7'
   ?'К концу расчётных суток подтвердилось, что давление превысило 7 мбар. Это время проверки, а не точная минута пересечения порога.'
   :raw.text;
  entries.push({key:raw.key,kind:'world',when,day:raw.day,title:raw.title,text});
 }
 // fromDay is provided only by a snapshot actually using the species ledger.
 // Do not infer the effective date from release time or from the viewer's wall clock.
 const day=sample.atmosphere?.fromDay,when=epoch+day*DAY;
 if(Number.isInteger(day)&&day>=0&&when<=selectedMs){
  entries.push({key:'method-species-ledger',kind:'method',when,day,title:'Начался раздельный учёт газов',
   text:'Теперь для газов рассчитываются отдельные запасы и потоки. Новые строки в составе атмосферы означают смену метода, а не внезапный приток газа.'});
 }
 // Keep real observations first if they share the timestamp of a method change.
 return entries.sort((a,b)=>b.when-a.when);
}
