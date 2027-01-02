/** Q295 experimental atomic presentation rollover. Same-origin immutable
 * edition + shared pool. Old frame stays visible and interactive until the
 * candidate has the exact selected cursor, compatible identity and verified
 * new data. No physics, no automatic replacement of a lost archive minute. */
import {POLICY} from './policy.mjs';
const $=id=>document.getElementById(id),need=(x,m)=>{if(!x)throw Error(m)},sha=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join(''),decoder=new TextDecoder('utf-8',{fatal:true});
let active=null,busy=false,revision=0,lastError=null,swaps=0,failures=0,blocked=null,polls=0;
const status=(s)=>{$('status').textContent=s};
async function get(url,limit){const u=new URL(url,document.baseURI);need(u.origin===location.origin,'Чужой адрес издания');const ac=new AbortController(),timer=setTimeout(()=>ac.abort(),8000);let rd,complete=false;
 try{const r=await fetch(u,{cache:'no-store',credentials:'same-origin',redirect:'error',signal:ac.signal});need(r.ok&&r.url===u.href,'Издание недоступно (HTTP '+r.status+')');rd=r.body.getReader();const out=[];let n=0;for(;;){const x=await rd.read();if(x.done)break;need(x.value instanceof Uint8Array&&n+x.value.length<=limit,'Слишком большой манифест');out.push(x.value);n+=x.value.length}complete=true;const b=new Uint8Array(n);let at=0;for(const x of out){b.set(x,at);at+=x.length}return b}
 catch(e){if(ac.signal.aborted)throw Error('Проверка издания превысила время ожидания');throw e}
 finally{clearTimeout(timer);if(!complete){ac.abort();if(rd)try{await rd.cancel()}catch{}}if(rd)rd.releaseLock()}}

function pointerShape(p){need(p?.schema==='living-mars-active-release-v1'&&/^ed-[a-f0-9]{64}$/.test(p.release)&&p.descriptorSha256===p.release.slice(3)&&p.identity===POLICY.identity&&Number.isSafeInteger(p.end)&&Number.isSafeInteger(Date.parse(p.generatedUtc))&&new Date(Date.parse(p.generatedUtc)).toISOString()===p.generatedUtc&&Date.parse(p.generatedUtc)<=p.end,'Несовместимое или повреждённое издание');need(Date.parse(p.generatedUtc)<=Date.now(),'Издание имеет будущее время выпуска')}
async function pointer(){const p=JSON.parse(decoder.decode(await get('../active.json',16384)));pointerShape(p);return p}
async function descriptor(p){const b=await get('../'+p.release+'/release.json',128*1024);need(await sha(b)===p.descriptorSha256,'Манифест издания повреждён');const d=JSON.parse(decoder.decode(b));need(d.schema==='living-mars-rollover-release-v1'&&d.identity===p.identity&&d.generatedUtc===p.generatedUtc&&d.coverage.endUtcMs===p.end&&d.cssSha256===POLICY.cssSha256&&Array.isArray(d.files)&&d.files.some(f=>f.path==='index.html')&&d.files.some(f=>f.path==='style.css'&&f.sha256===POLICY.cssSha256),'Издание несовместимо с текущим интерфейсом');return d}
function wait(fn,ms=60000){const t=performance.now();return new Promise((ok,no)=>{const poll=()=>{try{const x=fn();if(x)return ok(x);if(performance.now()-t>ms)return no(Error('Проверка издания не завершилась; повторите позже'));setTimeout(poll,80)}catch(e){no(e)}};poll()})}
function iframe(p,hidden){const el=document.createElement('iframe');el.src='../'+p.release+'/';el.title='Живой Марс · проверенное издание';if(hidden)el.className='candidate';document.body.appendChild(el);return el}
function state(el){const w=el.contentWindow,d=w.document.documentElement.dataset;return {w,d,modelMs:Number(d.staticFrame),utcMs:Number(d.staticUtc),mode:d.staticMode,ready:d.ready==='true'&&!!w.q295SelectExact,values:['temperature','pressure','water','life','oxygen','interval-preview'].map(id=>w.document.getElementById(id)?.textContent)}}
async function ready(el,p,d){await wait(()=>{const s=state(el);if(s.d.q266History==='error'||s.d.ready==='limited')throw Error('Новый интерфейс не смог открыть проверенный снимок');return s.ready});const s=state(el),b=await s.w.q266Init;need(b.meta.identitySha256===p.identity&&b.meta.sourceCommit===d.sourceCommit&&b.meta.presentationProjection.projectedRowsSha256===d.projectedRowsSha256&&JSON.stringify(b.meta.coverage)===JSON.stringify(d.coverage)&&s.utcMs<=Date.now(),'Новая редакция не совпадает с манифестом');return s}
function bind(el){const w=el.contentWindow;for(const e of ['pointerdown','keydown','input','change','scroll','wheel'])w.document.addEventListener(e,()=>revision++,{capture:true,passive:true})}
async function first(){let el;try{const p=await pointer(),d=await descriptor(p);el=iframe(p,false);await ready(el,p,d);active={p,d,el};bind(el);$('loading').hidden=true;status('Издание проверено');lastError=null}catch(e){el?.remove();$('loading').querySelector('p').textContent='Не удалось открыть издание. '+String(e.message||e);lastError=String(e.message||e);status(lastError)}}
async function check(auto=false){if(busy)return;busy=true;$('check').disabled=true;let candidate=null,attempt=null,selected=null;try{
 if(!active){await first();return}
 const p=await pointer();if(p.release===active.p.release){if(!auto)status('Уже открыто актуальное издание');return}
 need(p.identity===active.p.identity&&Date.parse(p.generatedUtc)>Date.parse(active.p.generatedUtc)&&p.end>=active.p.end,'Более старое или несовместимое издание отклонено');
 const old=state(active.el),token=revision;attempt=p.release;selected=old.mode==='live'?null:old.modelMs;if(auto&&blocked?.release===attempt&&blocked?.modelMs===selected)return;need(old.ready&&Number.isSafeInteger(old.modelMs)&&Number.isSafeInteger(old.utcMs),'Текущий кадр не готов');
 const oldExact=await old.w.q266Resident.exactRow(old.modelMs,old.utcMs),oldUI=old.w.q211State?.capture();status('Проверяется новое издание; текущая карта остаётся доступна');
 const d=await descriptor(p);candidate=iframe(p,true);const s=await ready(candidate,p,d);
 if(old.mode!=='live'){
  need(old.utcMs>=d.coverage.startUtcMs&&old.utcMs<=d.coverage.endUtcMs,'Выбранная архивная запись вне нового издания');
  await wait(()=>{need(revision===token,'Выбор изменился; обновление отменено');const st=s.w.q266Resident.stats();if(st.error&&st.availableStart>old.utcMs)throw Error('Архив кандидата недоступен');return st.availableStart<=old.utcMs&&st.availableEnd>=old.utcMs});
  let exact;try{exact=await s.w.q266Resident.exactRow(old.modelMs,old.utcMs)}catch{throw Error('Точная архивная запись не входит в новое издание; прежнее сохранено')}
  need(JSON.stringify(exact)===JSON.stringify(oldExact),'Выбранный архивный снимок изменился');
  await s.w.q295SelectExact({mode:'archive',modelMs:old.modelMs,utcMs:old.utcMs});const x=state(candidate);
  need(x.modelMs===old.modelMs&&x.utcMs===old.utcMs&&JSON.stringify(x.values)===JSON.stringify(old.values),'Новые дата и показатели не совпадают');
 }else{
  await s.w.q295SelectExact({mode:'live'});const x=state(candidate),q=s.w.q266Resident.cursor(Date.now(),true);
  need(x.utcMs<=Date.now()&&x.modelMs===q.modelMs,'Новый текущий кадр не подтверждён');
 }
 if(oldUI){if(oldUI.compare?.frames){const times=Object.values(oldUI.compare.frames).map(f=>f.ms);if(times.length){await wait(()=>{const st=s.w.q266Resident.stats();if(st.error)throw Error('История для сравнения недоступна');return st.historyReady})}}await s.w.q211State.restore(oldUI)}
 need(revision===token&&(!oldUI||old.w.q211State.unchanged(oldUI)),'Выбор изменился; обновление отменено');
 const newest=await pointer();need(newest.release===p.release,'Указатель меняется; повторите проверку');
 const x=state(candidate);if(old.mode!=='live')need(x.modelMs===old.modelMs&&x.utcMs===old.utcMs&&JSON.stringify(x.values)===JSON.stringify(old.values),'Кандидат изменился перед переходом');else need(x.utcMs<=Date.now()&&x.modelMs===candidate.contentWindow.q266Resident.cursor(Date.now(),true).modelMs,'Текущий кадр кандидата изменился перед переходом');
 candidate.className='';active.el.remove();active={p,d,el:candidate};candidate=null;bind(active.el);active.el.contentWindow.q211State?.afterSwap();swaps++;lastError=null;blocked=null;status('Новое издание проверено и открыто');
 }catch(e){candidate?.remove();failures++;lastError=String(e.message||e);if(lastError.includes('Точная архивная запись не входит')||lastError.includes('Выбранная архивная запись вне'))blocked={release:attempt,modelMs:selected};status(lastError+' · повторите проверку')}finally{busy=false;$('check').disabled=false}}
$('check').onclick=()=>check(false);
setInterval(()=>{if(!document.hidden&&!busy){polls++;check(true)}},60_000);
window.q295Control={check,active:()=>active?.p??null,stats:()=>({busy,revision,swaps,failures,polls,blocked,lastError,active:active?.p??null,frames:document.querySelectorAll('iframe').length})};
await first();
