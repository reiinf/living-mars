// The notebook records events at the head of the *observed* history. The
// archive cursor only points into that history; it never creates or deletes a note.
import {DAY} from './static-constants.js';

// A projection of a sample, not the sample's mutable simulation records. Guard
// the cutoff here too: even an inadvertently supplied later frame can't leak a note.
export function journalForSnapshot(sample,epoch,throughMs){
 if(!Number.isFinite(epoch)||!Number.isFinite(throughMs)||throughMs<epoch)return [];
 const entries=[];
 for(const raw of [...sample.notes].reverse()){
  const when=epoch+raw.day*DAY;
  if(!Number.isInteger(raw.day)||raw.day<0||when>throughMs)continue;
  const text=raw.key==='pressure7'
   ?'К концу расчётных суток подтвердилось, что давление превысило 7 мбар. Это время проверки, а не точная минута пересечения порога.'
   :raw.text;
  entries.push({key:raw.key,kind:'world',when,day:raw.day,title:raw.title,text});
 }
 // A ledger exists only once this world actually reached its first detailed
 // chapter. This is a note about the *method*, not a physical event on Mars.
 const day=sample.atmosphere?.fromDay,when=epoch+day*DAY;
 if(Number.isInteger(day)&&day>=0&&when<=throughMs&&!(day===0&&sample.atmosphere?.escapeMethod?.fromDay===0)){
  entries.push({key:'method-species-ledger',kind:'method',when,day,title:'Начался раздельный учёт газов',
   text:'С этого снимка запасы и потоки газов рассчитываются по отдельности. Это смена метода, а не внезапный приток газа.'});
 }
 // A future rule in world.json is not yet a physical event or an observed method.
 const cut=sample.atmosphere?.escapeMethod?.fromDay,cutMs=epoch+cut*DAY;
 if(cut===0&&day===0&&cutMs<=throughMs){
  entries.push({key:'method-resolved-genesis',kind:'method',when:cutMs,day:0,title:'Единый расчёт с начала',
   text:sample.daily?.engine==='climate-v9'?'Архив пересчитан с исходного снимка по модели IX: учитывается теплообмен одновременно с таянием и замерзанием, в тех же заданных условиях и с тем же запасом воды. Это изменение метода, а не новый источник воды или тепла.':sample.daily?.engine==='climate-v8'?'Архив пересчитан с исходного снимка по модели VIII: уточнены отклик температуры на CO₂ и масштаб связывания O₂. Новое вещество и тепло не добавлялись.':sample.daily?.engine==='climate-v7'?'Архив пересчитан с исходного снимка по модели VII. Для аналога NaCl уточнена зависимость температуры плавления от концентрации, а не изменён запас соли или воды.': 'Архив пересчитан с исходного снимка по модели VI: газовый и водный балансы открыты в начальном состоянии. Это редакция модели, не событие на планете. Состав задан сценарием, не измерен.'});
 }else if(Number.isInteger(cut)&&cut>0&&cutMs<=throughMs){
  entries.push({key:'method-selective-escape',kind:'method',when:cutMs,day:cut,title:'Уточнён расчёт ухода газов',
   text:'Вместо общего процента для всей атмосферы учитывается часть каналов ухода отдельных газов. Давление, недра, связанные вещества и ранее ушедшие массы на границе не менялись.'});
 }
 // Real observations first at a shared timestamp (stable sort).
 return entries.sort((a,b)=>b.when-a.when);
}

// All existing milestones are recorded at integral model days. Recompute at
// most once per completed model day (also on clock rollback), not on every scrub/frame.
// A sample for the selected cursor is usable iff it is from that SAME day.
export function createKnownJournal(world){
 let lastDay=null,entries=[];
 return (throughMs,cursorSample)=>{
  const day=Number.isFinite(throughMs)?Math.floor((throughMs-world.epoch)/DAY):-1;
  if(day!==lastDay){
   entries=day<0?[]:journalForSnapshot(cursorSample?.day===day?cursorSample:world.sample(throughMs),world.epoch,throughMs);
   lastDay=day;
  }
  return entries;
 };
}

// 'later' always means later than the reader's cursor, never a forecast. At a
// shared clock time only the entry the reader opened is the selected link.
export function journalPositions(entries,view,preferredKey){
 const exact=entries.filter(e=>e.when===view.ms);
 const key=view.mode==='archive'&&!view.playing?(exact.find(e=>e.key===preferredKey)??exact[0])?.key:null;
 return entries.map(e=>e.key===key?'selected':e.when>view.ms?'later':e.when===view.ms&&view.mode==='archive'?'same':'past');
}

export const JOURNAL_VISIBLE=3;
const flags={later:'Позже выбранного снимка',selected:'Время выбранного снимка',same:'То же время снимка',past:''};
const kindOf=e=>e.kind==='method'?'Метод расчёта':e.key==='genesis'?'Исходный снимок':'Состояние мира';
const dayOf=e=>String(e.day+1).padStart(2,'0');

export function createJournalRenderer({host,menu,timestamp,now=()=>Date.now(),toUtc=ms=>ms}){
 const doc=host.ownerDocument,el=tag=>doc.createElement(tag),option=(value,text)=>{const o=el('option');o.value=value;o.textContent=text;return o;};
 let observedWorld,known,lastKey=null,rows=[],disclosure=null,foldNote=null,oldExpanded=false;
 const text=(node,value)=>{if(node.textContent!==value)node.textContent=value;};
 function rebuild(entries){
  const focused=host.contains(doc.activeElement)?doc.activeElement:null;
  const focusedKey=focused?.dataset.journalKey,focusedSummary=!!focused&&focused.tagName==='SUMMARY';
  if(disclosure)oldExpanded=disclosure.open;
  const recent=el('ol'),older=el('ol'),options=doc.createDocumentFragment(),all=doc.createDocumentFragment();
  recent.className='journal-recent';recent.setAttribute('aria-label','Последние записи');older.setAttribute('aria-label','Предыдущие записи');all.append(recent);
  disclosure=null;foldNote=null;
  if(entries.length>JOURNAL_VISIBLE){
   disclosure=el('details');disclosure.className='journal-older';const summary=el('summary');foldNote=el('span');foldNote.className='journal-fold-note';
   summary.append('Предыдущие записи ('+(entries.length-JOURNAL_VISIBLE)+')',foldNote);disclosure.append(summary,older);disclosure.open=oldExpanded;all.append(disclosure);
  }
  rows=entries.map((entry,i)=>{
   const li=el('li'),date=el('time'),kind=el('span'),meta=el('div'),title=el('h3'),p=el('p'),jump=el('button'),actions=el('div'),flag=el('span');
   li.dataset.journalKey=entry.key;li.dataset.kind=entry.kind;meta.className='journal-meta';
   kind.className='journal-kind';kind.textContent=kindOf(entry);
   date.dateTime=new Date(toUtc(entry.when)).toISOString();date.title=date.dateTime;date.textContent='ДЕНЬ '+dayOf(entry)+' · '+timestamp(entry.when);
   meta.append(date,kind);title.textContent=entry.title;p.textContent=entry.text;
   actions.className='journal-actions';flag.className='journal-position';jump.type='button';jump.className='journal-jump';jump.dataset.journalKey=entry.key;jump.dataset.ms=String(entry.when);
   actions.append(jump,flag);li.append(meta,title,p,actions);(i<JOURNAL_VISIBLE?recent:older).append(li);
   const label='День '+dayOf(entry)+' · '+kind.textContent+' · '+entry.title,op=option(entry.key,label);op.dataset.ms=String(entry.when);options.append(op);
   return {entry,li,jump,flag,op,label};
  });
  host.replaceChildren(all);menu.replaceChildren(option('','Выбрать запись'),options);menu.disabled=entries.length===0;
  // New notes arriving at midnight must not strand keyboard focus. Preserve
  // the visitor's disclosure choice when just navigating between snapshots.
  const active=focusedKey&&rows.find(r=>r.entry.key===focusedKey);
  if(active){if(disclosure?.contains(active.li))disclosure.open=true;active.jump.focus({preventScroll:true});}
  else if(focusedSummary&&disclosure)disclosure.querySelector('summary').focus({preventScroll:true});
 }
 function update(world,view,cursorSample,preferredKey){
  if(world!==observedWorld){observedWorld=world;known=createKnownJournal(world);lastKey=null;}
  // `total` is the timeline's model elapsed span, independent of A/B, playback
  // or cursor. Its start is clamped to epoch; a pre-epoch clock has no log yet.
  const through=Math.min(world.epoch+view.total,now()),entries=journalForSnapshot(cursorSample,world.epoch,through);
  const key=entries.map(e=>e.key+':'+e.when).join('|');
  if(key!==lastKey){rebuild(entries);lastKey=key;}
  const positions=journalPositions(entries,view,preferredKey);let foldedCurrent=false;
  for(let i=0;i<rows.length;i++){
   const pos=positions[i],{entry,li,jump,flag,op,label}=rows[i],current=pos==='selected';foldedCurrent||=current&&i>=JOURNAL_VISIBLE;
   if(li.dataset.position===pos)continue;
   li.dataset.position=pos;text(flag,flags[pos]);const caption=current?'Снимок открыт':'Открыть снимок';
   jump.setAttribute('aria-current',current?'time':'false');jump.setAttribute('aria-label',caption+': '+entry.title+(pos==='later'?' (позже выбранного снимка)':''));
   text(jump,caption);text(op,label+(flags[pos]?' · '+flags[pos]:''));
  }
  if(foldNote)text(foldNote,foldedCurrent?' · Здесь открытый снимок':'');
 }
 return {update};
}
