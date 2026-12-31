// Only static publication coordination. No physical computation or cross-identity auto-upgrade.
const $=id=>document.getElementById(id);
const HEX=/^[a-f0-9]{64}$/,HASH40=/^[a-f0-9]{40}$/,MAX_DESCRIPTOR=768*1024,MAX_MANIFEST=768*1024;
const must=(v,m)=>{if(!v)throw Error(m)},safe=Number.isSafeInteger;
const text=b=>new TextDecoder('utf-8',{fatal:true}).decode(b);
const hex=bytes=>Array.from(new Uint8Array(bytes),b=>b.toString(16).padStart(2,'0')).join('');
const sha=async b=>hex(await crypto.subtle.digest('SHA-256',b));
async function get(rel,limit,signal){
 const url=new URL(rel,location.href);must(url.origin===location.origin,'Иной источник');
 const r=await fetch(url,{cache:'no-store',credentials:'omit',redirect:'error',signal});
 must(r.ok&&r.body,'HTTP '+r.status);const n=r.headers.get('content-length');if(n!==null)must(/^\d+$/.test(n)&&Number(n)<=limit,'Лимит HTTP');
 const rd=r.body.getReader(),pieces=[];let count=0;
 try{for(;;){const {done,value}=await rd.read();if(done)break;count+=value.byteLength;must(count<=limit,'Лимит загрузки');pieces.push(value)}}finally{try{await rd.cancel()}catch{}rd.releaseLock()}
 const b=new Uint8Array(count);let offset=0;for(const p of pieces){b.set(p,offset);offset+=p.length}return b;
}
const parse=b=>JSON.parse(text(b));
const covKeys=['startUtcMs','endUtcMs','startModelMs','endModelMs'];
const covEq=(a,b)=>a&&b&&covKeys.every(k=>a[k]===b[k]);
const covValid=c=>c&&covKeys.every(k=>safe(c[k]))&&c.startUtcMs<=c.endUtcMs&&c.startModelMs<=c.endModelMs;
let active=null,candidate=null,busy=false,policy=null;
const viewEq=(a,b)=>a&&b&&a.mode===b.mode&&(a.mode==='live'||a.modelMs===b.modelMs&&a.utcMs===b.utcMs)&&!a.playing&&!b.playing;
function status(s){$('release-status').textContent=s}
window.addEventListener('message',e=>{
 if(e.origin!==location.origin)return;
 const m=e.data;if(m?.protocol!=='Q205')return;
 const rec=[active,candidate].find(x=>x?.frame.contentWindow===e.source&&(x.frameEdition??x.id)===m.edition&&x.token===m.token);
 if(!rec)return;
 if(m.type==='view'&&safe(m.data?.modelMs)&&safe(m.data?.utcMs)&&['archive','live'].includes(m.data.mode)){rec.view=m.data}
 if(rec!==candidate)return;
 if(m.type==='failed')rec.reject(Error('Новая редакция не прошла загрузку'));
 if(m.type==='ready')rec.resolve(m.data);
});
async function describe(id,signal){
 must(HEX.test(id||''),'Недопустимый ID редакции');
 const base='releases/'+id+'/';
 const rb=await get(base+'release.json',MAX_DESCRIPTOR,signal);must(await sha(rb)===id,'Хеш редакции');
 const d=parse(rb);
 must(d.poolSchema==='q210-shared-v1'&&d.schema==='living-mars-static-edition-v1'&&HASH40.test(d.sourceCommit)&&HEX.test(d.identity)&&HEX.test(d.manifestSha256)&&covValid(d.coverage),'Формат редакции');
 must(policy.approvedIdentities.includes(d.identity),'Не утверждена физическая редакция');
 const g=Date.parse(d.generatedUtc);must(safe(g)&&new Date(g).toISOString()===d.generatedUtc&&g<=Date.now(),'Будущее время генерации');
 const entries=Object.entries(d.files||{});must(entries.length>0&&entries.length<=2000,'Инвентарь файлов');
 for(const [path,f] of entries){must(/^[a-zA-Z0-9_./-]+$/.test(path)&&!path.split('/').some(s=>!s||s.startsWith('.'))&&safe(f.bytes)&&f.bytes>0&&HEX.test(f.sha256),'Инвентарь файла');}
 must(entries.reduce((n,[,d])=>n+d.bytes,0)<100*1024*1024,'Лимит редакции');
 for(const p of ['index.html','src/app.js','src/static-adapter.js','src/edition-bridge.js','data/world.json','data/observation-clock.json','data/snapshots/manifest.json'])must(d.files[p],'Нет основного файла');
 const mb=await get(base+'data/snapshots/manifest.json',MAX_MANIFEST,signal),mh=await sha(mb);must(mh===d.manifestSha256&&d.files['data/snapshots/manifest.json'].sha256===mh&&d.files['data/snapshots/manifest.json'].bytes===mb.length,'Хеш манифеста');
 const m=parse(mb);must(m.identitySha256===d.identity&&m.generatedUtc===d.generatedUtc&&covEq(m.coverage,d.coverage),'Привязка манифеста');
 const side=d.files['data/snapshots/rollups/manifest.json'];
 if(side){const b=await get(base+'data/snapshots/rollups/manifest.json',MAX_MANIFEST,signal),r=parse(b);must(b.length===side.bytes&&await sha(b)===side.sha256&&r.snapshotManifestSha256===mh&&r.identitySha256===d.identity&&covEq(r.coverage,d.coverage),'Привязка сводок');}
 return {id,d,base,g};
}
async function refresh(manual=false){
 if(busy)return;busy=true;$('refresh').disabled=true;
 let rec=null;const ctrl=new AbortController(),timeout=setTimeout(()=>ctrl.abort(),25000);
 try{
  if(!policy){const p=parse(await get('policy.json',8192,ctrl.signal));must(Array.isArray(p.approvedIdentities)&&p.approvedIdentities.length===1&&p.approvedIdentities.every(x=>HEX.test(x)),'Политика утверждения');policy=Object.freeze(p)}
  const head=parse(await get('active.json',4096,ctrl.signal));must(head.schema==='living-mars-static-head-v1'&&HEX.test(head.active)&&(!head.previous||HEX.test(head.previous)),'Указатель редакции');
  if(active?.id===head.active){status(Date.now()>active.d.coverage.endUtcMs?'Покрытие закончилось, новая редакция пока не опубликована.':'Редакция актуальна.');return}
  if(active&&active.view?.mode==='archive'&&!manual){status('Доступна новая редакция. Архив сохранён; можно проверить обновление вручную.');return}
  const next=await describe(head.active,ctrl.signal);
  if(active){
   must(next.d.identity===active.d.identity,'Смена физической редакции требует отдельного утверждения');
   must(!active.d.files['data/snapshots/rollups/manifest.json']||next.d.files['data/snapshots/rollups/manifest.json'],'Сводки новой редакции отсутствуют');
   must(next.g>Date.parse(active.d.generatedUtc),'Получена прежняя редакция');
   must(next.d.coverage.startUtcMs<=active.d.coverage.startUtcMs&&next.d.coverage.endUtcMs>=active.d.coverage.endUtcMs,'Сокращение покрытия');
   must(next.d.coverage.endUtcMs>=Date.now(),'Новая редакция уже исчерпана');
   must(active.view&&!active.view.playing,'Сначала остановите воспроизведение архива');
  }
  if(active){
   // Data-only handoff is possible only for the SAME shell code, metadata and art.
   const nonData=d=>Object.fromEntries(Object.entries(d.files).filter(([p])=>!p.startsWith('data/snapshots/')));
   const oldFiles=nonData(active.d),newFiles=nonData(next.d);
   must(JSON.stringify(oldFiles)===JSON.stringify(newFiles)&&active.d.sharedAssets.bundle===next.d.sharedAssets.bundle,'Новая оболочка требует ручной перезагрузки; старая сохранена');
   must(active.frame.contentWindow.q217Swap,'Однокадровая передача недоступна');
   status('Проверяем новый пакет данных; глобус остаётся открытым…');
   const proof=await active.frame.contentWindow.q217Swap({id:next.id,d:next.d,base:next.base},ctrl.signal);
   // Child already committed synchronously after validation; do not throw or await postcommit.
   active={...active,...next,view:proof,frameEdition:active.frameEdition??active.id};
   document.documentElement.dataset.edition=next.id;status('Открыта проверенная редакция '+next.id.slice(0,12));return;
  }
  const selection=active?.view??{mode:'live',modelMs:0,utcMs:0,playing:false};
  const frame=document.createElement('iframe');frame.title='Глобус Марса';frame.className='candidate';frame.inert=true;frame.setAttribute('aria-hidden','true');
  const token=hex(crypto.getRandomValues(new Uint8Array(16)));
  const params=new URLSearchParams({edition:next.id,manifest:next.d.manifestSha256,token,mode:selection.mode,modelMs:String(selection.modelMs),rollups:next.d.files['data/snapshots/rollups/manifest.json']?.sha256||''});
  rec={...next,frame,token,selection,view:null};
  candidate=rec;
  const ready=new Promise((resolve,reject)=>{rec.resolve=resolve;rec.reject=reject;ctrl.signal.addEventListener('abort',()=>reject(Error('Истёк срок проверки новой редакции')),{once:true})});
  frame.src=next.base+'index.html?'+params;
  status('Проверяем новую редакцию; прежняя остаётся открытой…');$('display').append(frame);
  const proof=await ready;must(!ctrl.signal.aborted,'Отменено');
  must(proof?.identity===next.d.identity&&covEq(proof.coverage,next.d.coverage)&&safe(proof.modelMs)&&safe(proof.utcMs)&&proof.mode===selection.mode,'Несогласованный кадр');
  must(!next.d.files['data/snapshots/rollups/manifest.json']||proof.rollups===true,'Сводки нового кадра не проверены');
  must(frame.contentDocument?.documentElement.dataset.ready==='true'&&frame.contentDocument.documentElement.dataset.staticUtc===String(proof.utcMs)&&frame.contentDocument.documentElement.dataset.staticFrame===String(proof.modelMs),'Неполная UI');
  if(active){
   const view=active.frame.contentDocument?.documentElement.dataset;
   must(viewEq(selection,active.view)&&view?.staticMode===selection.mode&&view?.requestedMode===selection.mode&&view?.staticPlaying==='false','Курсор изменился во время проверки');
   if(selection.mode==='archive')must(Number(view.staticUtc)===selection.utcMs&&Number(view.staticFrame)===selection.modelMs,'Курсор изменился во время проверки');
   if(selection.mode==='archive')must(selection.modelMs===proof.modelMs&&selection.utcMs===proof.utcMs,'Точный кадр отсутствует в новой редакции; откройте «Сейчас»');
  }
  // Synchronous paint boundary: after all checks, expose the complete candidate and retire old DOM.
  const old=active;rec.view={mode:proof.mode,modelMs:proof.modelMs,utcMs:proof.utcMs,playing:false};active=rec;candidate=null;document.documentElement.dataset.edition=rec.id;
  frame.classList.remove('candidate');frame.inert=false;frame.removeAttribute('aria-hidden');old?.frame.remove();
  status(Date.now()>rec.d.coverage.endUtcMs?'Покрытие закончилось; последний рассчитанный кадр.':'Открыта проверенная редакция '+rec.id.slice(0,12));
 }catch(e){if(rec&&rec!==active)rec.frame.remove();candidate=null;status((active?'Сохранена прежняя редакция. ':'Нет проверенной редакции. ')+String(e.message||e))}
 finally{clearTimeout(timeout);busy=false;$('refresh').disabled=false}
}
$('refresh').onclick=()=>refresh(true);
window.setInterval(()=>{if(!document.hidden)refresh()},60000);
refresh();
