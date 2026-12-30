const ids=['valles','hellas'],el=id=>document.getElementById(id);
let worker=null,timer=null,last=0,ticks=0,maxGap=0,started=0;
function reset(){
 if(worker)worker.terminate();worker=null;if(timer)clearInterval(timer);timer=null;
 for(const id of ids)el(id).disabled=false;el('cancel').disabled=true;
}
function start(site){
 if(worker)return;
 for(const id of ids)el(id).disabled=true;el('cancel').disabled=false;
 el('progress').value=0;el('status').textContent='Расчёт…';el('result').textContent='';
 last=started=performance.now();ticks=0;maxGap=0;
 timer=setInterval(()=>{const now=performance.now();maxGap=Math.max(maxGap,now-last);last=now;ticks++;},50);
 const active=worker=new Worker(new URL('./worker.mjs',import.meta.url),{type:'module'});
 active.onmessage=({data})=>{
  if(worker!==active)return;
  if(data.kind==='progress'){el('progress').value=data.row.time_s;el('status').textContent='Расчёт: '+data.row.time_s.toFixed(0)+' / 3600 с';}
  else if(data.kind==='done'){
   const r=data.result;r.ui_wall_s=(performance.now()-started)/1000;r.ui_timer_ticks=ticks;r.ui_max_tick_gap_ms=maxGap;
   el('result').textContent=JSON.stringify(r,null,2);el('result').dataset.state='done';
   el('status').textContent='Готово: '+data.site+' · '+r.seconds.toFixed(2)+' с · '+r.unequal_cells+' отличающихся ячеек';reset();
  }else if(data.kind==='error'){el('status').textContent=data.message;el('result').dataset.state='error';reset();}
 };
 active.onerror=e=>{if(worker!==active)return;el('status').textContent=e.message;el('result').dataset.state='error';reset();};
 el('result').dataset.state='running';active.postMessage({site});
}
for(const id of ids)el(id).addEventListener('click',()=>start(id));
el('cancel').addEventListener('click',()=>{reset();el('status').textContent='Остановлено.';el('result').dataset.state='cancelled';});
