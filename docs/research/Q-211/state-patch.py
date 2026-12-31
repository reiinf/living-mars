"""Experimental Q205 patch. Only write a new disposable stage."""
import pathlib as P
import shutil,json,hashlib,sys
HERE=P.Path(__file__).resolve().parent
def replace(file,old,new):
 s=file.read_text()
 assert s.count(old)==1,(file,old,s.count(old))
 file.write_text(s.replace(old,new))
def patch(stage):
 src=stage/'src'
 g=src/'globe.js'
 replace(g,'return {focus,focusAt,setLayer,','''return {captureCamera(){return {yaw,tilt,zoom,spin,probe:probe?{...probe}:null,selected:selected?{...selected}:null,busy:pointer.size>0||!!goal};},
  restoreCamera(c){
   if(![c.yaw,c.tilt,c.zoom].every(Number.isFinite)||c.zoom<MIN_ZOOM||c.zoom>MAX_ZOOM||typeof c.spin!=='boolean')throw Error('Invalid camera');
   yaw=c.yaw;tilt=c.tilt;goal=null;selected=c.selected;hover=null;probe=c.probe;setSpin(c.spin);setZoom(c.zoom);notifyProbe();dirty=true;request();
  },focus,focusAt,setLayer,''')
 c=src/'comparison.js'
 replace(c,'return {sync};','''return {sync,capture(){return {region,frames:frames?{a:{ms:frames.a.ms,s:frames.a.s},b:{ms:frames.b.ms,s:frames.b.s}}:null};},
  async restore(saved,loadExact){
   if(!saved||!Number.isInteger(saved.region)||saved.region<0||saved.region>=SITES.length)throw Error('Invalid comparison state');
   region=saved.region;$('compare-region').value=String(region);
   if(saved.frames){
    const a=await loadExact(saved.frames.a.ms),b=await loadExact(saved.frames.b.ms);
    if(JSON.stringify(a.s)!==JSON.stringify(saved.frames.a.s)||JSON.stringify(b.s)!==JSON.stringify(saved.frames.b.s))throw Error('Снимки сравнения изменились');
    frames={a,b};render();sync();
   }
  }};''')
 a=src/'static-adapter.js'
 replace(a,'return {world,manifest,report(ms)','''let comparisonReader=null;
 return {world,manifest,async exact(ms,utc){
   if(!comparisonReader){comparisonReader=createPlayback({manifestUrl:url,fetcher:pinnedFetch});}
   const r=await comparisonReader.seek(utc);
   if(r.status!=='ready'||r.frame?.modelMs!==ms||r.frame.utcMs!==utc||r.manifest?.identitySha256!==manifest.identitySha256)throw Error('Точный снимок A/B недоступен');
   return {ms,s:r.frame.s};
 },report(ms)''')
 at=src/'regional-atlas.js'
 replace(at,'},open(){if(!loaded)load();','''},capture(){return {index,mode,camera:{...camera},probe:probe?{...probe}:null,loaded,state,busy:!!drag};},
 async restore(s){
  if(index!==s.index||!['overview','relief'].includes(s.mode))throw Error('Invalid local atlas state');
  mode=s.mode;camera=atlasCamera(s.camera);
  if(s.loaded||loaded){await load();if(s.state==='ready'&&state!=='ready')throw Error('Карта не загружена');}
  probe=s.probe;paint();
 },open(){if(!loaded)load();''')
 j=src/'journal-navigation.js'
 replace(j,'const through=view.ms,entries=journalForSnapshot(cursorSample,world.epoch,through);','const through=Math.min(world.epoch+view.total,now()),entries=journalForSnapshot(cursorSample,world.epoch,through);')
 app=src/'app.js'
 replace(app,'source=await openStatic(worldBytes,clockBytes);','''source=await openStatic(worldBytes,clockBytes);\n const jc=source.manifest.coverage;try{journalHead=(await source.exact(jc.endModelMs,jc.endUtcMs)).s;document.documentElement.dataset.journalHead='ready';}catch{document.documentElement.dataset.journalHead='unavailable';const note=document.createElement('p');note.textContent='Полный журнал недоступен: не удалось проверить историю; показаны только записи выбранного кадра до текущего времени.';$('journal').prepend(note);}''')
 replace(app,'let source,lastRequested=null,serial=0,pending=false;','let source,journalHead,lastRequested=null,serial=0,pending=false;')
 replace(app,'.update(world,v,s,selectedJournalKey);','.update(world,v,journalHead??s,selectedJournalKey);')
 replace(app,"document.documentElement.dataset.ready='true';","""installQ211State({source,observationClock,comparison,globe,timeline,modelNow,selectLayer,clearPole,setImpactSelection,renderHydrology,renderObservation,regionalAtlasUI,last:()=>lastView,
   state:()=>({layer,environmentField,inspectRegion,activeSite,hydroRegion,causeRegion,poleFocus,impactSelection,impactLight}),
   apply:s=>{
      layer=s.layer;environmentField=s.environmentField;inspectRegion=s.inspectRegion;activeSite=s.activeSite;hydroRegion=s.hydroRegion;causeRegion=s.causeRegion;hoverRegion=null;
      $('environment-field').value=environmentField;$('inspect-region').value=String(inspectRegion);$('cause-region').value=String(causeRegion);
      clearPole();poleFocus=s.poleFocus;if(poleFocus){$('pole-'+poleFocus).setAttribute('aria-pressed','true');$('pole-note').hidden=false;renderPoleContext(poleFocus);requestIceContext();}
      setImpactSelection(s.impactSelection);selectLayer(s.layer);inspectRegion=s.inspectRegion;$('inspect-region').value=String(inspectRegion);renderHydrology(lastView.s,lastView.v);renderObservation(lastView.s,lastView.v);
   }});
 document.documentElement.dataset.ready='true';""")
 replace(app,"import {editionSelection,editionEvent}","import {installQ211State} from './q211-state.js';\nimport {editionSelection,editionEvent}")
 shutil.copyfile(HERE/'q211-state.js',src/'q211-state.js')
 al=stage/'module-allowlist.json'; l=json.loads(al.read_text());l.append('q211-state.js');al.write_text(json.dumps(sorted(l))+'\n')

def build(source,out):
 assert not out.exists() and source.resolve()!=out.resolve()
 out.mkdir(parents=True)
 head=json.loads((source/'active.json').read_text())
 ids=[head['previous'],head['active']]
 result=[]
 for i in ids:
  s=source/'releases'/i
  d=json.loads((s/'release.json').read_text())
  t=out/'releases'/i
  shutil.copytree(s,t)
  patch(t)
  r=t/'release.json';r.unlink()
  d['researchSourceSha256'].update({f'Q-211/{n}':hashlib.sha256((HERE/n).read_bytes()).hexdigest() for n in ('state-patch.py','q211-state.js')})
  d['files']={p.relative_to(t).as_posix():{'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in sorted(t.rglob('*')) if p.is_file()}
  b=(json.dumps(d,ensure_ascii=False,sort_keys=True,separators=(',',':'))+'\n').encode()
  new=hashlib.sha256(b).hexdigest();r.write_bytes(b);t.rename(t.with_name(new));result.append(new)
 for n in ('policy.json','index.html','switcher.mjs'):shutil.copyfile(source/n,out/n)
 replace(out/'index.html','Q205 · только рассчитанные записи','Q211 · только рассчитанные записи')
 sw=out/'switcher.mjs'
 replace(sw,'  // Synchronous paint boundary:', '''  // Transfer state after verified cursor and before commit. Fail closed if interaction changes.
  if(active){
   const oldApi=active.frame.contentWindow.q211State,newApi=frame.contentWindow.q211State;
   must(oldApi&&newApi,'Передача состояния недоступна');
   must(active.frame.contentDocument.documentElement.dataset.journalHead!=='ready'||frame.contentDocument.documentElement.dataset.journalHead==='ready','Полный журнал не проверен');
   const saved=oldApi.capture();
   await newApi.restore(saved);
   must(!ctrl.signal.aborted&&oldApi.unchanged(saved),'Вид изменился во время проверки');
   must(viewEq(selection,active.view)&&active.frame.contentDocument.documentElement.dataset.requestedMode===selection.mode,'Курсор изменился');
  }
  // Synchronous paint boundary:''')
 replace(sw,"frame.classList.remove('candidate');frame.inert=false;frame.removeAttribute('aria-hidden');old?.frame.remove();","frame.classList.remove('candidate');frame.inert=false;frame.removeAttribute('aria-hidden');old?.frame.remove();frame.contentWindow.q211State?.afterSwap();")
 (out/'active.json').write_text(json.dumps({'schema':head['schema'],'active':result[1],'previous':result[0]},separators=(',',':'))+'\n')
 print(json.dumps({'previous':result[0],'active':result[1]}))
if __name__=='__main__':build(P.Path(sys.argv[1]),P.Path(sys.argv[2]))
