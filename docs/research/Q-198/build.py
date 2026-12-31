#!/usr/bin/env python3
"""Stage isolated actual UI. Existing repo is read only. Requires Python 3."""
import argparse, pathlib, shutil, re, hashlib, json
p=argparse.ArgumentParser()
p.add_argument('stage',type=pathlib.Path)
p.add_argument('--repo',type=pathlib.Path,default=pathlib.Path(__file__).resolve().parents[3])
p.add_argument('--fixture',type=pathlib.Path)
a=p.parse_args(); root=a.repo.resolve(); stage=a.stage.resolve(); here=pathlib.Path(__file__).parent
assert not stage.exists() and root not in stage.parents, 'Use a new directory outside the repository'
stage.mkdir(parents=True); (stage/'src').mkdir(); (stage/'data').mkdir()
fixture=a.fixture or root/'docs/research/Q-196/chrome-fixture'
shutil.copytree(fixture, stage/'data/snapshots')
# Assets link only in temporary test stage; deployable static asset tree can instead be copied.
(stage/'assets').symlink_to(root/'assets',target_is_directory=True)
for path in ['data/world.json','data/observation-clock.json']:
 shutil.copy2(root/path,stage/path)
shutil.copy2(root/'style.css',stage/'style.css')
html=(root/'index.html').read_text()
assert 'id="timeline"' in html
html=html.replace('<html lang="ru">','<html lang="ru" data-static-overlay="Q198">')
html=html.replace('<body>','<body><aside id="static-status" role="status" style="position:relative;padding:12px;background:#282c32;color:#fff;overflow-wrap:anywhere">Q198 · чтение предварительно рассчитанных кадров. Загрузка…</aside>',1)
(stage/'index.html').write_text(html)
src=root/'src'
w=(src/'world.js').read_text(); h=(src/'hydrology.js').read_text()
constants=w[w.index('export const DAY'):w.index('const stageOf')]+h[h.index('const profile='):h.index('function spec(')]
constants+="\nexport function initialHydrology(id){return {ice:HYDROLOGY_SITES[id].iceKgM2,liquid:0,vapor:0}}\nexport const COLUMN_HEIGHT_M=Object.freeze({});\nexport function nearSurfacePressure(){throw Error('Legacy estimates unavailable in Q198')}\n"
(stage/'src/static-constants.js').write_text(constants)
# Only presentation modules in dependency graph are staged; no solver files.
deny={'world.js','checkpoint-cache.js','water-replay.js','hydroclimate.js','hydrology.js','hydrology-coupled.js','airclimate.js','atmosphere.js','climate.js','geology.js','species-escape.js','co2-response.js','nacl-liquidus.js','geochemistry.js','cycle-panel.js','observation-window-view.js','observation-window.js'}
def replace(text,old,new):
 assert text.count(old)==1,old
 return text.replace(old,new)
def slice_replace(text,start,end,new):
 i=text.index(start);j=text.index(end,i);return text[:i]+new+text[j:]
# Extract only the published solar convention and pure presentation helper, not geochemical code.
g=(src/'geochemistry.js').read_text()
print([x for x in g.splitlines() if 'MEAN_MARS_SOLAR_WM2' in x or 'function incidentSolarPotential' in x])
for f in src.glob('*.js'):
 if f.name in deny:continue
 t=f.read_text()
 t=t.replace("from './world.js'","from './static-constants.js'").replace("from './hydrology.js'","from './static-constants.js'").replace("from './hydroclimate.js'","from './static-constants.js'")
 if f.name=='laboratory.js':
  t=replace(t,"import {openAtmosphere,diagnoseAtmosphere} from './atmosphere.js';","")
  t=slice_replace(t,'export function scenarioPreview','const $=','export function scenarioPreview(){return null;}\n')
 if f.name=='energy.js':
  t=t[:t.index('export function scalePatchToPlanet')]
  t=t.replace("from './geochemistry.js'","from './solar-presentation.js'")
 if f.name=='journal-navigation.js':
  t=replace(t,'const through=Math.min(world.epoch+view.total,now()),entries=known(through,cursorSample);','const through=view.ms,entries=journalForSnapshot(cursorSample,world.epoch,through);')
 if f.name=='timeline.js':
  t=replace(t,'export function createTimeline(epoch){','export function createTimeline(epoch,coverageEnd){')
  t=replace(t,'const actual=now=>Math.max(epoch,Number.isFinite(now)?now:epoch);','const actual=now=>Math.max(epoch,Math.min(coverageEnd,Number.isFinite(now)?now:epoch));\n const bound=()=>coverageEnd;')
  t=t.replace('const limit=actual(now);','const limit=bound();').replace("selected=limit;return;","selected=actual(now);return;").replace("mode='live';playing=false;selected=limit;","mode='archive';playing=false;selected=limit;").replace('const end=actual(now)','const end=bound()').replace('epoch,actual(now));','epoch,bound());').replace('atEnd?actual(now):','atEnd?bound():')
 if f.name=='app.js':
  for line in ['createCheckpointWorld','createWaterReplay','installInterval','installCyclePanel']:
   t='\n'.join(x for x in t.split('\n') if not x.startswith('import {'+line+'}'))
  t="import {openStatic,staticInterval,degrade,showStatus} from './static-adapter.js';\n"+t
  t=slice_replace(t,'let preparingView=null','function renderState(v){',"""let source,lastRequested=null,serial=0,pending=false;
async function showState(v=timeline.view(modelNow(),performance.now())){
 const target=v.mode==='live'?Date.now():observationClock.firstUtc(v.ms), ticket=++serial;
 pending=true; const snap=await source.select(target);
 if(ticket!==serial)return null;pending=false;
 if(!snap.frame||!['ready','before-coverage','after-coverage'].includes(snap.status)){showStatus(snap,target);return null;}
 const f=snap.frame,age=f.modelMs-world.epoch,exact={...v,ms:f.modelMs,age,day:Math.floor(age/DAY),progress:v.total?age/v.total:0,utcMs:f.utcMs};
 const out=renderState(exact);showStatus(snap,target);if(v.mode==='live'&&f.utcMs!==target){$('mode-label').textContent='БЛИЖАЙШИЙ КАДР';$('epoch-label').textContent='ЭПОХА НА КАДРЕ';}document.documentElement.dataset.staticFrame=String(f.modelMs);document.documentElement.dataset.staticUtc=String(f.utcMs);
 return out;
}
""")
  t=t.replace('v={...v,utcMs:observationClock.asOfUtc(v.ms)};','// UTC is the verified record timestamp, never a reconstructed instant.')
  t=slice_replace(t,'function installPolarLab(){','function installHydrology(){','')
  t=replace(t,"surfaceObserverUI=installSurfaceObserver({world,seek:seekSnapshot});","degrade('surface-observer','График поверхности недоступен: не все точные промежуточные кадры опубликованы. Региональный атлас и фазы в выбранном кадре доступны ниже.');")
  # opening from journal: render first, announce exact selected separately
  t=t.replace("'. Показания на странице относятся к этому моменту.'","'. Запрошен кадр; точное время доступной записи показано вверху.'")
  t=slice_replace(t,' world=await createCheckpointWorld',' window.setInterval',""" source=await openStatic(worldBytes,clockBytes);
 world=source.world;observationClock=createObservationClock(world.epoch,source.manifest.clockPolicy);waterBasis=waterBases(spec);waterReplay=null;
 timeline=createTimeline(world.epoch,source.manifest.coverage.endModelMs);
 $('epoch').textContent=timestamp(world.epoch);$('epoch').dateTime=new Date(world.epoch).toISOString();
 installTimeline();installHydrology();
 degrade('cycles','Условные численные опыты недоступны в статическом режиме: расчёт выполняется только при сборке.');
 degrade('polar-lab','Условная полярная лаборатория недоступна в статическом режиме.');
 intervalUI=staticInterval(source,observationClock);
 let s=await showState(timeline.view(modelNow(),performance.now()));if(!s)throw Error('Нет проверенной записи');
 comparison=installComparison({world,waterReplay,getSelected:()=>lastView?.v.ms??world.epoch,seek:seekSnapshot,now:()=>source.manifest.coverage.endModelMs,toUtc:observationClock.firstUtc,asOfUtc:observationClock.asOfUtc});let wasPlaying=false;
""")
  t=t.replace('if(v.playing||wasPlaying||perf-lastRefresh>=1000)showState(v);','if(!pending&&(v.playing||wasPlaying||v.mode==="live"&&perf-lastRefresh>=1000))showState(v);')
  t=t.replace("main().catch(()=>{","main().catch(e=>{console.error(e);")
  # Avoid removing IDs needed by other handlers.
 (stage/'src'/f.name).write_text(t)
(stage/'src/static-adapter.js').write_text((here/'static-adapter.js').read_text())
shutil.copy2(root/'docs/research/Q-197/playback.mjs',stage/'src/playback.mjs')
# The only solar helper used by energy is a pure geometry view, not a time step.
m=re.search(r'export const MEAN_MARS_SOLAR_WM2[^;]+;',g)
f=re.search(r'export function incidentSolarPotential\([^\n]*\n.*?\n}',g,re.S)
assert m and f
(stage/'src/solar-presentation.js').write_text("import {sunlight} from './solar.js';\n"+m.group()+"\n"+re.search(r"const validCoordinate[^;]+;",g).group()+"\n"+f.group()+"\n")
# Explicitly traverse static imports and prune unused modules so a staged site cannot serve legacy solvers.
modules=stage/'src'; visited=set()
def visit(name):
 if name in visited:return
 path=modules/name; assert path.is_file(),f'Missing static module {name}'
 visited.add(name)
 for child in re.findall(r"from ['\"]\./([^?'\"]+)(?:\?[^'\"]+)?['\"]",path.read_text()):
  visit(child)
visit('app.js');visit('detail-worker.js')
for f in modules.iterdir():
 if f.name not in visited:f.unlink()
(stage/'module-allowlist.json').write_text(__import__('json').dumps(sorted(visited),indent=2))
print(stage)
