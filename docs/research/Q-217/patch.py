#!/usr/bin/env python3
"""Q217 isolated data-only hot swap. Inputs are exact immutable Q210 artifacts."""
import argparse,importlib.util,json,shutil,hashlib,sys,os
from pathlib import Path as P
H=P(__file__).resolve().parent
ROOT=H.parents[2]
def module(name,file):
 s=importlib.util.spec_from_file_location(name,file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
q210=module('q210',H.parent/'Q-210/release.py');q211=module('q211',H.parent/'Q-211/state-patch.py')
req=q210.req;sha=q210.sha;pack=q210.pack;read=q210.read;rep=q210.q.replace

def patch_edition(stage,hot):
 q211.patch(stage)
 if not hot:return
 src=stage/'src';s=src/'static-adapter.js'
 # New explicit edition binding, never derive the mutable data route from original iframe URL.
 t=s.read_text();i=t.index('const url=');j=t.index('const date=',i)
 t=t[:i]+'''const initialURL=new URL('./data/snapshots/manifest.json',document.baseURI);
const params=new URLSearchParams(location.search),HEX=/^[a-f0-9]{64}$/;
const initialBinding={url:initialURL,manifest:params.get('manifest'),rollups:params.get('rollups')};
function boundFetch({url,manifest:pinnedManifest,rollups:pinnedRollups,signal}){
 if(!HEX.test(pinnedManifest||'')||!HEX.test(pinnedRollups||'')||url.origin!==location.origin)throw Error('Missing edition pins');
 const snapshots=new URL('.',url),pool=new URL('../../shared-chunks/',new URL('../../',url));
 return async (input,options={})=>{
  const candidate=new URL(input,location.href);if(candidate.origin!==url.origin||!candidate.pathname.startsWith(snapshots.pathname)||candidate.search||candidate.hash)throw Error('Outside edition');
  const relative=candidate.pathname.slice(snapshots.pathname.length),chunk=/^(?:rollups\\/)?chunks\\/[a-f0-9]{64}\\.json\\.gz$/.test(relative);
  const pin=relative==='manifest.json'?pinnedManifest:relative==='rollups/manifest.json'?pinnedRollups:null;
  if(!pin&&!chunk)throw Error('Unapproved data route');
  const signals=[options.signal,signal].filter(Boolean);const r=await fetch(chunk?new URL(relative.split('/').at(-1),pool):candidate,{...options,signal:signals.length?AbortSignal.any(signals):undefined,redirect:'error'});
  if(!pin||!r.ok)return r;
  const reader=r.body.getReader(),blocks=[];let n=0;
  try{for(;;){const {done,value}=await reader.read();if(done)break;n+=value.byteLength;if(n>768*1024)throw Error('Edition manifest budget');blocks.push(value);}}
  finally{try{await reader.cancel()}catch{}reader.releaseLock()}
  const bytes=new Uint8Array(n);let off=0;for(const b of blocks){bytes.set(b,off);off+=b.byteLength}
  if(await sha256(bytes)!==pin)throw Error('Edition manifest digest');
  return new Response(bytes,{status:200,headers:r.headers});
 };
}
''' + t[j:]
 t=t.replace('export async function openStatic(worldBytes,clockBytes){','''export async function openStatic(worldBytes,clockBytes,binding=initialBinding){
 const url=new URL(binding.url),pinnedFetch=boundFetch({...binding,url});''')
 # pool route should resolve edition document directory to preview root; URL snapshots/../../ is edition root.
 s.write_text(t)
 app=src/'app.js'
 rep(app,'source=await openStatic(worldBytes,clockBytes);','''let reader=await openStatic(worldBytes,clockBytes);
 // The world facade is stable: comparison, surface observer, interval renderer and journal close over it once.
 source=Object.freeze({get manifest(){return reader.manifest;},world:Object.freeze({epoch:reader.world.epoch,sample:ms=>reader.world.sample(ms)}),
  report:ms=>reader.report(ms),surface:(...args)=>reader.surface(...args),select:utc=>reader.select(utc),exact:(...args)=>reader.exact(...args)});''')
 rep(app,'const out=renderState(exact);','const out=renderState(exact);') # anchor only
 rep(app,'let source,journalHead,lastRequested=null,serial=0,pending=false;','let source,journalHead,lastRequested=null,serial=0,pending=false,swapPreparing=false;')
 rep(app,'if(!pending&&(v.playing','if(!swapPreparing&&!pending&&(v.playing')
 rep(app,' const f=snap.frame,age=f.modelMs-world.epoch,exact=', ' return paintVerified(v,snap,target);\n}\nfunction paintVerified(v,snap,target){\n const f=snap.frame,age=f.modelMs-world.epoch,exact=')
 # Interval's memoized row already checked exact on archive swap, but always invalidate for transaction render.
 rep(src/'rollup-interval-view.js','return {sync(ms,s,mode){','return {invalidate(){key=\'\';detail=null;},sync(ms,s,mode){')
 rep(src/'timeline.js',' return {view,seek,seekSeconds',' return {setCoverage(end){if(!Number.isSafeInteger(end)||end<epoch)throw Error(\'Неверное покрытие\');coverageEnd=end;},view,seek,seekSeconds')
 rep(src/'detail-lod.js',"new URL('./detail-worker.js',import.meta.url)","new URL(window.q217WorkerUrl||'./detail-worker.js',import.meta.url)")
 rep(app," document.documentElement.dataset.ready='true';", ''' window.q217WorkerUrl=new URL('./src/detail-worker.js',document.baseURI).href;
 window.q217Swap=async function(next,signal){
  if(swapPreparing||pending||timeline.view(modelNow(),performance.now()).playing)throw Error('Дождитесь загрузки кадра; остановите архив');
  const original=reader,oldView={...lastView.v},oldSample=lastView.s,oldHead=journalHead,oldEnd=source.manifest.coverage.endModelMs;
  const saved=window.q211State.capture(),beforeSerial=serial;
  const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b),must=(x,m)=>{if(!x)throw Error(m)};
  if(oldView.mode!=='archive'&&oldView.mode!=='live')throw Error('Некорректный режим');
  if(!document.documentElement.dataset.ready||document.documentElement.dataset.ready!=='true')throw Error('Глобус ещё не готов');
  swapPreparing=true;
  try{
   const editionBase=new URL(next.base,parent.location.href),url=new URL('data/snapshots/manifest.json',editionBase);
   const candidate=await openStatic(worldBytes,clockBytes,{url,manifest:next.d.manifestSha256,rollups:next.d.files['data/snapshots/rollups/manifest.json'].sha256,signal});
   const m=candidate.manifest,end=m.coverage;
   must(m.identitySha256===source.manifest.identitySha256&&['startUtcMs','endUtcMs','startModelMs','endModelMs'].every(k=>m.coverage[k]===next.d.coverage[k]),'Несогласованный манифест');
   // Prove the old displayed row and associated rollups are still exactly available.
   const oldRoll=original.report(oldView.ms),oldWindows=[7,30].flatMap(span=>[0,1,2].map(i=>original.surface(oldView.ms,i,span)));
   const prior=await candidate.select(oldView.utcMs);
   const common=prior.status==='ready'&&prior.frame.utcMs===oldView.utcMs&&prior.frame.modelMs===oldView.ms;
   must(common||oldView.mode==='live','Точный кадр отсутствует; откройте «Сейчас»');
   if(common){
    must(same(prior.frame.s,oldSample),'Точный общий кадр изменён');
    must(candidate.report(oldView.ms)&&(!oldRoll||same(candidate.report(oldView.ms),oldRoll))&&[7,30].flatMap(span=>[0,1,2].map(i=>candidate.surface(oldView.ms,i,span))).every((x,j)=>x&&(!oldWindows[j]||same(x,oldWindows[j]))),'Сводки прежнего кадра изменились или отсутствуют');
   }
   for(const ab of Object.values(saved.compare.frames||{})){
    const r=await candidate.exact(ab.ms,observationClock.firstUtc(ab.ms));must(same(r.s,ab.s),'Снимки сравнения изменились');
   }
   const newHead=(await candidate.exact(end.endModelMs,end.endUtcMs)).s;
   must(newHead.notes&&(!oldHead||oldHead.notes.every(note=>newHead.notes.some(n=>same(n,note)))),'История журнала потеряна');
   // The live frame may move forward but never jumps beyond the verified candidate.
   const target=oldView.mode==='live'?Date.now():oldView.utcMs;
   const snap=common&&target===oldView.utcMs?prior:await candidate.select(target);
   must(snap.status==='ready'&&snap.frame&&candidate.report(snap.frame.modelMs),'Новая точная запись и сводки не проверены');
   // End async preparation. All checks precede any mutation of visible state.
   must(!signal.aborted&&reader===original&&serial===beforeSerial&&!pending&&window.q211State.unchanged(saved),'Вид изменился во время проверки');
   const oldStatus=$('static-status').textContent,oldMode=$('mode-label').textContent,oldEpoch=$('epoch-label').textContent,oldWorker=window.q217WorkerUrl;
   const oldDataset={...document.documentElement.dataset};
   try{
    reader=candidate;journalHead=newHead;timeline.setCoverage(end.endModelMs);intervalUI.invalidate();
    const v=timeline.view(modelNow(),performance.now());
    paintVerified(v,snap,target);
    document.documentElement.dataset.journalHead='ready';window.q217WorkerUrl=new URL('src/detail-worker.js',editionBase).href;
    document.documentElement.dataset.q217Revision=next.id;
    return {mode:lastView.v.mode,modelMs:lastView.v.ms,utcMs:lastView.v.utcMs,playing:false};
   }catch(error){
    // Synchronous rollback, no new renderer. Old reader remains strongly reachable until commit.
    reader=original;journalHead=oldHead;timeline.setCoverage(oldEnd);intervalUI.invalidate();window.q217WorkerUrl=oldWorker;
    renderState(oldView);$('static-status').textContent=oldStatus;$('mode-label').textContent=oldMode;$('epoch-label').textContent=oldEpoch;
    for(const k of Object.keys(document.documentElement.dataset))if(!(k in oldDataset))delete document.documentElement.dataset[k];
    Object.assign(document.documentElement.dataset,oldDataset);throw error;
   }
  }finally{swapPreparing=false;}
 };
 document.documentElement.dataset.ready='true';''')
 # On later lazy worker creation use currently retained edition path even if iframe's shell ID is retired.
 # No mutable module imports; descriptor compatibility compares every local file except snapshot manifests.

def shell_patch(store,hot):
 sw=store/'switcher.mjs'; rep(store/'index.html','Q205 · только рассчитанные записи','Q217 · только рассчитанные записи' if hot else 'Q211/Q210 · только рассчитанные записи')
 if not hot:
  rep(sw,'  // Synchronous paint boundary:', '''  if(active){
   const oldApi=active.frame.contentWindow.q211State,newApi=frame.contentWindow.q211State;
   must(oldApi&&newApi,'Передача состояния недоступна');
   must(active.frame.contentDocument.documentElement.dataset.journalHead!=='ready'||frame.contentDocument.documentElement.dataset.journalHead==='ready','Полный журнал не проверен');
   const saved=oldApi.capture();await newApi.restore(saved);
   must(!ctrl.signal.aborted&&oldApi.unchanged(saved),'Вид изменился во время проверки');
   must(viewEq(selection,active.view)&&active.frame.contentDocument.documentElement.dataset.requestedMode===selection.mode,'Курсор изменился');
  }
  // Synchronous paint boundary:''')
  rep(sw,"old?.frame.remove();","old?.frame.remove();frame.contentWindow.q211State?.afterSwap();")
  return
 rep(sw,'x.id===m.edition','(x.frameEdition??x.id)===m.edition')
 rep(sw,'  const selection=active?.view??','''  if(active){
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
  const selection=active?.view??''')

def convert(src,dest,hot):
 # Never edit public or input artifact. Build immutable rehashed copy with input source proof and exact same chunks.
 p,ds,expected=q210.validate_store(src);req(not dest.exists(),'destination exists');shutil.copytree(src,dest)
 result={}
 for old in p['retained']:
  t=dest/'releases'/old;d=read(t/'release.json');(t/'release.json').unlink();patch_edition(t,hot)
  d['researchSourceSha256'].update({f'Q-211/{n}':sha((H.parent/'Q-211'/n).read_bytes()) for n in ('state-patch.py','q211-state.js')});d['researchSourceSha256']['Q-217/patch.py']=sha((H/'patch.py').read_bytes())
  d['files']=q210.inv(t);b=pack(d);new=sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));result[old]=new
 shell_patch(dest,hot)
 a=[result[i] for i in p['retained']];(dest/'active.json').write_bytes(pack({'schema':p['schema'],'active':a[0],'previous':a[1] if len(a)>1 else None,'retained':a}))
 _,_,inv=q210.validate_store(dest);return {'ids':result,'bytes':sum(x.stat().st_size for x in dest.rglob('*') if x.is_file()),'files':len(inv)}
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--dual',action='store_true');x=a.parse_args();print(json.dumps(convert(x.source,x.dest,not x.dual),indent=2))
