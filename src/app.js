import {DAY,STAGES,SITES} from './world.js';
import {makeGlobe,MIN_ZOOM,MAX_ZOOM} from './globe.js?v=46398693728d';
import {createTimeline} from './timeline.js';
import {createCheckpointWorld} from './checkpoint-cache.js';
import {createObservationClock} from './observation-clock.js';
import {createJournalRenderer} from './journal-navigation.js';
import {causeView,signed} from './causes.js?v=0.9.23';
import {OBSERVATION_FIELDS,POLAR_TARGETS,displayFieldNote,observation,regionWeather} from './observation.js';
import {layoutRegionLabels} from './region-labels.js';
import {estimateTemperature,solarTimeText,coordinateText,sunlight,solarAt} from './solar.js';
import {renderAtmosphere,renderChemistry,scenarioPreview} from './laboratory.js';
import {waterBases} from './water-basis.js';
import {createWaterReplay} from './water-replay.js';
import {COLUMN_HEIGHT_M,nearSurfacePressure} from './hydroclimate.js';
import {IMPACT_SITE,FRACTURE_SITE,drawImpactInset} from './impact.js';
import {scaleBarFor} from './view-scale.js';
import {energyDiagnostic} from './energy.js';
import {energyConstraintsDiagnostic,auditWaterHeat} from './energy-constraints.js';
import {makeContextViewer} from './context-viewer.js';
import {OBSERVED_FISSURE_SITE} from './context-map.js';
import {installComparison} from './comparison.js';
import {installInterval} from './observation-window-view.js';
import {installCyclePanel} from './cycle-panel.js';
import {loadIceContext,iceContextAt} from './ice-context.js';
import {installGroundSection} from './ground-section.js';
import {installSurfaceObserver} from './surface-observer.js';
import {installRegionalAtlas} from './regional-atlas.js';
const $=id=>document.getElementById(id);
const fmt=(x,n)=>x.toLocaleString('ru-RU',{minimumFractionDigits:n,maximumFractionDigits:n}).replace('-','−');
const two=x=>String(x).padStart(2,'0');
const defaultHelp='Наведите или коснитесь точки. Тяните для вращения, приближайте колесом или двумя пальцами.';
let exitGlobeFullscreen=async()=>{};
function installFullscreen(){
 const box=$('planet-observer'),btn=$('fullscreen'),path=btn.querySelector('path'),
   chrome=$('fullscreen-chrome'),tools=$('fullscreen-tools'),menu=$('fullscreen-menu');
 let fallback=false,expanded=false,returnFocus=null;
 // Relocate the actual controls, not cloned widgets or a second model of
 // their state. The original parents/next siblings restore the normal page.
 const movable=[['layer-switch','fullscreen-layer-host'],['globe-controls','fullscreen-controls-host'],
  ['globe-coordinates','fullscreen-coordinates-host'],['layer-slot','fullscreen-detail-host']].map(([id,host])=>{
   const el=$(id);return {el,host:$(host),parent:el.parentNode,next:el.nextSibling};
  });
 function reveal(show,focus=false){
  menu.hidden=!show;tools.setAttribute('aria-expanded',String(show));box.classList.toggle('fullscreen-menu-open',show);
  if(show){globe?.clearProbe();if(focus)($('layer-switch').querySelector('[aria-pressed=true]')||$('fullscreen-menu-close')).focus({preventScroll:true});}
  else if(focus)tools.focus({preventScroll:true});
 }
 tools.onclick=()=>reveal(menu.hidden,true);$('fullscreen-menu-close').onclick=()=>reveal(false,true);
 $('fullscreen-exit').onclick=()=>exit();
 $('fullscreen-journal').onchange=e=>{
  const option=e.target.selectedOptions[0];if(!option?.value)return;
  openJournalSnapshot(Number(option.dataset.ms),option.value);e.target.value='';reveal(false);$('globe').focus({preventScroll:true});
 };
 $('fullscreen-site').onchange=e=>{
  const choice=e.target.value;if(!choice)return;
  if(choice==='impact'||choice==='fracture')selectImpact(choice==='impact'?IMPACT_SITE:FRACTURE_SITE);
  else selectSite(Number(choice));
  e.target.value='';reveal(false);$('globe').focus({preventScroll:true});
 };
 box.addEventListener('pointerdown',e=>{
  if(expanded&&!menu.hidden&&!menu.contains(e.target)&&!chrome.contains(e.target)&&!$('impact-dialog').open)reveal(false);
 },true);
 function sync(){
  const now=fallback||document.fullscreenElement===box;
  if(now===expanded)return;expanded=now;
  box.classList.toggle('is-expanded',fallback);document.body.classList.toggle('mars-fullscreen',fallback);
  reveal(false);chrome.hidden=!now;
  if(now){
   box.setAttribute('role','dialog');box.setAttribute('aria-label','Полноэкранный глобус Марса');if(fallback)box.setAttribute('aria-modal','true');
   for(const {el,host} of movable)host.append(el);
  }else{
   box.removeAttribute('role');box.removeAttribute('aria-label');box.removeAttribute('aria-modal');
   for(const {el,parent,next} of movable)parent.insertBefore(el,next?.parentNode===parent?next:null);
  }
  btn.setAttribute('aria-pressed',String(now));btn.setAttribute('aria-label',now?'Выйти из полноэкранного режима':'На весь экран');btn.title=now?'Выйти из полноэкранного режима (Esc)':'На весь экран';
  path.setAttribute('d',now?'M10 4v6H4m16 0h-6V4m0 16v-6h6m-16 0h6v6':'M4 10V4h6m4 0h6v6m0 4v6h-6m-4 0H4v-6');
  if(now)$('globe').focus({preventScroll:true});else{(returnFocus||btn).focus({preventScroll:true});returnFocus=null;}globe?.clearProbe();globe?.refresh();syncArchiveDock();
 }
 async function exit(){
  if(fallback){fallback=false;sync();}
  else if(document.fullscreenElement===box){try{await document.exitFullscreen();}catch{}sync();}
 }
 async function enter(){
  returnFocus=document.activeElement||btn;
  if(typeof box.requestFullscreen==='function'&&document.fullscreenEnabled!==false){
   try{await box.requestFullscreen();if(document.fullscreenElement===box){sync();return;}}catch{}
  }
  fallback=true;sync();
 }
 btn.disabled=false;btn.addEventListener('click',()=>expanded?exit():enter());
 document.addEventListener('fullscreenchange',sync);
 document.addEventListener('keydown',e=>{
  if(!expanded||$('impact-dialog')?.open)return;
  if(e.key==='Escape'){e.preventDefault();exit();}
  if(e.key==='Tab'){const els=[...box.querySelectorAll('button:not(:disabled),canvas[tabindex],input:not(:disabled),select:not(:disabled),a[href],summary')].filter(el=>el.getClientRects().length>0&&el.tabIndex>=0);if(!els.length)return;
   if(e.shiftKey&&document.activeElement===els[0]){e.preventDefault();els.at(-1).focus();}
   else if(!e.shiftKey&&document.activeElement===els.at(-1)){e.preventDefault();els[0].focus();}}
 });
 return exit;
}
// Internal timeline, journal and A/B cursors are model instants, not UTC.
let observationClock;
const modelNow=()=>observationClock.modelAtUtc(Date.now());
let intervalUI,cycleUI,world,waterBasis,waterReplay,globe,timeline,activeSite=-1,journalUI,selectedJournalKey=null,causeRegion=1,lastRefresh=0;
let layer='world',environmentField='temperature',inspectRegion=0,poleFocus=null,lastView=null,lastLegend='',comparison=null,hoverRegion=null;
let impactSelection=null,impactLight='relief',impactReady=false;
let heightMapState='new',detailState='global',detailMeta={},currentZoom=1,currentZoomCap=MAX_ZOOM,centralScale=null,lastPinnedAnnouncement='';
const detailShortNames={overview:'VIKING', 'mdim-6k':'MDIM 2.1 · 6K','mdim-12k':'MDIM 2.1 · 12K',mixed:'РАЗНЫЕ УРОВНИ'};
function detailSourceText(){
 if(detailMeta.tier)return detailShortNames[detailMeta.tier]||detailMeta.source||'КАРТА';
 return detailState==='global'?'VIKING':'MDIM 2.1';
}
function detailLongText(){
 const tier=detailMeta.tier,requested=detailMeta.requestedTier,source=detailSourceText();
 const resolution=Number.isFinite(detailMeta.sourcePixelKm)&&detailMeta.sourcePixelKm>0?' · шаг растрового слоя по экватору ≈ '+(detailMeta.sourcePixelKm>=1?fmt(detailMeta.sourcePixelKm,2)+' км/пикс.':fmt(1000*detailMeta.sourcePixelKm,0)+' м/пикс.'):''; 
 if(!tier)return detailState==='global'?'Глобальная мозаика Viking. При приближении подгружаются доступные подробные данные; масштаб не создаёт новые наблюдения.':detailState==='loading'?'Подробные данные загружаются: сейчас виден предыдущий уровень.':detailState==='partial'?'Часть подробных данных недоступна, используются и более грубые участки.':'Доступна более подробная поверхность MDIM 2.1; это исходные данные, а не новый рисунок.';
 const actual=tier==='mixed'?'В кадре данные нескольких уровней'+(resolution?' · для более грубых участков'+resolution.replace(' ·',''):'')+'.':('В кадре: '+source+resolution+'.');
 const target=requested?detailShortNames[requested]||requested:'подробный слой';
 const readyFraction=Number.isFinite(detailMeta.fineCoverage)&&detailMeta.fineNeeded>0?Math.max(0,Math.min(1,detailMeta.fineCoverage)):null;
 const coverage=readyFraction!==null?' Подробный слой доступен для '+(readyFraction===1?'100%':readyFraction>0&&readyFraction<.01?'<1%':Math.floor(100*readyFraction)+'%')+' запрошенной части кадра.':'';
 if(detailState==='loading')return actual+' Загружается '+target+'; пока виден предыдущий уровень.'+coverage;
 if(detailState==='partial')return actual+' Недостающие участки остаются более грубыми.'+coverage;
 if(tier==='mdim-12k')return actual+' Глобальное покрытие: все широты и долготы. Увеличение не дорисовывает новый рельеф.';
 return actual+' При приближении может подгружаться более подробный исходный слой.';
}
function renderViewScale(){
 const box=$('map-scale'),label=$('map-scale-value'),line=$('map-scale-line'),source=$('map-scale-source');
 const q=scaleBarFor(centralScale,innerWidth<=670?64:86);
 box.hidden=!q||currentZoom<1.6;
 if(box.hidden)return;
 label.textContent=q.label+' · центр';line.style.width=q.pixels+'px';
 box.dataset.km=String(q.distanceKm);box.dataset.kmPerPixel=String(centralScale);
 box.setAttribute('aria-label','Приблизительно '+q.label+' в центре кадра');
 const full=document.fullscreenElement===$('planet-observer')||$('planet-observer').classList.contains('is-expanded');
 source.hidden=!full||!['world','environment'].includes(layer);
 source.textContent=source.hidden?'':detailSourceText()+(detailState==='loading'?' · загрузка':detailState==='partial'?' · частично':'');
}
function updateZoomDisplay(z=currentZoom){
 currentZoom=z;$('zoom').textContent=Math.round(z*100)+'%';
 $('zoom').title='Приближение относительно глобального обзора; доступно до '+Math.round(currentZoomCap*100)+'%.';
 $('minus').disabled=z<=MIN_ZOOM+.001;$('plus').disabled=z>=currentZoomCap-.001;
 $('plus').title=$('plus').disabled?'Достигнут максимальный доступный масштаб '+Math.round(currentZoomCap*100)+'%':'Приблизить';
 renderViewScale();
}
function detailLabel(){
 const tag=$('map-detail');
 if(layer==='thermal'){tag.textContent='ТЕМПЕРАТУРА / МОДЕЛЬ';}
 else if(layer==='elevation'){tag.textContent=heightMapState==='ready'?'MOLA / ВЫСОТЫ':heightMapState==='error'?'MOLA / НЕДОСТУПНО':'MOLA / ЗАГРУЗКА';}
 else tag.textContent=detailMeta.tier?detailSourceText()+(detailState==='loading'?' / ЗАГРУЗКА':detailState==='partial'?' / ЧАСТИЧНО':''):{global:'VIKING / ОБЗОР',loading:'РЕЛЬЕФ / ЗАГРУЗКА',ready:'MDIM 2.1 / РЕЛЬЕФ',partial:'РЕЛЬЕФ / ЧАСТИЧНО'}[detailState];
 tag.dataset.state=detailState;tag.dataset.height=heightMapState;
 tag.dataset.tier=detailMeta.tier||'overview';tag.title=layer==='thermal'?'Расчётная температура, не тепловой снимок':layer==='elevation'?'Реальная высотная сетка MOLA, шаг 0,5°':detailLongText();
 $('world-tools').dataset.detailState=detailState;$('world-detail-heading').textContent='ПОВЕРХНОСТЬ МАРСА · '+detailSourceText();
 $('world-detail-status').textContent=detailLongText();renderViewScale();
}
let energyConstraintsRendered=false;
function renderEnergy(s,v){
 const q=energyDiagnostic(s),m=q.model,r=q.reference,sw=q.shortwave;
 $('energy-budget').dataset.basis=m.greenhouseBasis;
 put('energy-time','ДЕНЬ '+two(v.day+1)+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ'));
 put('energy-step-label','Полный расчётный шаг дня '+(s.day+1)+': К за 24 ч модели, не уже прошедшее изменение.');
 for(const [id,value] of [['energy-incoming',sw.globalMeanIncomingWm2],['energy-reflected',sw.globalMeanReflectedWm2],['energy-absorbed',sw.globalMeanAbsorbedWm2]])put(id,fmt(value,2)+' Вт/м²');
 put('energy-emitted-reference',fmt(r.annualEmittedWm2,1)+' ± '+fmt(r.annualEmittedUncertaintyWm2,1)+' Вт/м²');
 put('energy-greenhouse-basis',m.greenhouseBasis==='co2-partial-pressure'?'Атмосферный вклад · давление CO₂':'Атмосферный вклад · общее давление');
 for(const [id,value] of [['energy-model-direct',m.directKPerEarthDay],['energy-model-greenhouse',m.greenhouseProxyKPerEarthDay],['energy-model-cooling',m.coolingKPerEarthDay],['energy-model-total',m.totalKPerEarthDay]])put(id,signed(value,6)+' К/сут');
 put('energy-remaining',Number.isFinite(m.remainingHeatDegreeEq)?'Остаток внутреннего теплового запаса: '+fmt(m.remainingHeatDegreeEq,2)+' °C-экв. — условная сумма вкладов нагрева, не физический запас в джоулях.':'Для этой записи запас внутреннего тепла отдельно не рассчитан.');
 if(!energyConstraintsRendered){
  energyConstraintsRendered=true;const c=energyConstraintsDiagnostic(s),exp=n=>n.toExponential(2).replace('.',',').replace('e+','×10^'),j=q=>exp(q.min)+' – '+exp(q.max)+' Дж',range=(q,f,unit)=>f(q.min)+' … '+f(q.max)+' '+unit;
  put('energy-analogue-j',j(c.analogue.sensibleHeatJ));put('energy-step-j',j(c.analogue.referenceStep1KJ));
  put('energy-analogue-share',range(c.analogue.analogueShareOfStep1K,n=>fmt(n*100,4),'%'));
  put('energy-constraint-olr',range(c.radiation.outgoingWm2,n=>fmt(n,1),'Вт/м²'));
  put('energy-constraint-relative-olr',range(c.radiation.relativeToHistoricalOlrWm2,n=>fmt(n,1),'Вт/м²'));
  put('energy-constraint-net',range(c.radiation.conditionalNetToaWm2,n=>fmt(n,1),'Вт/м²'));
 }
}
function updateSun(sun,centerTime){
 const label='СОЛ '+two(sun.sol)+' · '+solarTimeText(centerTime);
 if($('sun-clock').textContent!==label)$('sun-clock').textContent=label;
 $('sun-clock').title='Условное местное солнечное время центра диска. Подсолнечная точка: '+coordinateText(sun.lat,sun.lon)+'. Сол длится 24 ч 39 мин 35 с.';
}
function renderProbe(point){
 const box=$('probe-info'),target=$('probe-target');
 if(!point||!lastView){if(!box.hidden){box.hidden=true;box.dataset.pinned='false';target.hidden=true;}if(lastPinnedAnnouncement)$('probe-announcement').textContent='';lastPinnedAnnouncement='';return;}
 const s=lastView.s,t=estimateTemperature(s,point.lat,point.lon,point.sun);
 box.hidden=false;box.dataset.pinned=String(point.pinned);box.dataset.phase=t.phase;
 box.dataset.lat=String(point.lat);box.dataset.lon=String(point.lon);box.dataset.instant=String(point.instant);
 $('probe-coord').textContent=coordinateText(point.lat,point.lon)+(point.visible?'':' · вне кадра');
 $('probe-clear').hidden=!point.pinned;$('probe-temp').textContent='≈ '+fmt(Math.round(t.temperature),0)+' °C';
 $('probe-day').textContent={day:'Дневная сторона',night:'Ночная сторона',twilight:'Сумерки'}[t.phase];
 $('probe-local').textContent='Местное время сола '+solarTimeText(t.localTime);
 $('probe-height').textContent=Number.isFinite(point.height)?'Высота MOLA ≈ '+(point.height>0?'+':'')+fmt(point.height/1000,1)+' км':point.heightStatus==='error'?'Высота недоступна':'Загрузка высот MOLA…';
 $('probe-basis').textContent='Средняя '+fmt(s.temp,1)+'°; широта '+signed(t.latitudePart,1)+'°; свет '+signed(t.lightPart,1)+'°.';
 let nearest=-1,dist=2.5;
 for(let i=0;i<SITES.length;i++){const a=Math.acos(sunlight(point.lat,point.lon,SITES[i]))*180/Math.PI;if(a<dist){dist=a;nearest=i;}}
 if(nearest>=0){const r=observation(s,nearest);$('probe-near').textContent='Рядом точка «'+r.name+'»: '+(s.hydrology?'T среды за суточный шаг ':'T шага ')+r.temperatureText+', влажная площадь '+r.waterText+', живой покров '+r.lifeText+'.';}
 else $('probe-near').textContent='Вне расчётных точек: вода и жизнь не определены.';
 const impactNote=$('probe-impact');
 impactNote.hidden=!point.impact;impactNote.textContent=point.impact?'Зона сценарного первичного удара. Рисунок поверхности вымышлен; высота MOLA показывает реальный фон без модельного кратера.':'';
 const scope=$('scope'),w=scope.clientWidth,h=scope.clientHeight,pw=box.offsetWidth,ph=box.offsetHeight,clamp=(n,a,b)=>Math.max(a,Math.min(n,b));
 const full=document.fullscreenElement===$('planet-observer')||$('planet-observer').classList.contains('is-expanded');
 const safeTop=full?50:32,safeBottom=full?$('timeline').offsetHeight+18:5,maxTop=Math.max(safeTop,h-ph-safeBottom);
 const left=point.visible?clamp(point.x+15+pw>w-6?point.x-pw-15:point.x+15,5,Math.max(5,w-pw-5)):6;
 const top=point.visible?clamp(point.y+13+ph>h-safeBottom?point.y-ph-13:point.y+13,safeTop,maxTop):safeTop;
 box.style.left=left+'px';box.style.top=top+'px';
 target.hidden=!point.visible;target.classList.toggle('pinned',point.pinned);target.style.left=point.x+'px';target.style.top=point.y+'px';
 const announcement=point.pinned?coordinateText(point.lat,point.lon):'';
 if(announcement&&announcement!==lastPinnedAnnouncement)$('probe-announcement').textContent='Закреплена точка '+announcement+', температура около '+Math.round(t.temperature)+' градусов. '+$('probe-local').textContent;
 lastPinnedAnnouncement=announcement;
}

const modelPoints=[...document.querySelectorAll('.model-point')],layerButtons=[...document.querySelectorAll('#layer-switch button')];
function renderLegend(s){
 const key=environmentField+Boolean(s.hydrology);if(lastLegend===key)return;lastLegend=key;
 const frag=document.createDocumentFragment(),definition=OBSERVATION_FIELDS[environmentField];
 for(const item of definition.legend){const span=document.createElement('span'),dot=document.createElement('i');span.className='legend-item';span.dataset.tone=item.tone;dot.setAttribute('aria-hidden','true');span.append(dot,document.createTextNode(item.label));frag.append(span);}
 $('layer-legend').replaceChildren(frag);
 $('layer-description').textContent=displayFieldNote(environmentField,s.hydrology)+' Только три точки наблюдения, не глобальная карта.';
}
function renderObservation(s,v){
 lastView={s,v};
 $('world-moment').textContent='ДЕНЬ '+two(v.day+1)+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ');
 if(layer==='thermal')$('thermal-moment').textContent='ДЕНЬ '+two(v.day+1)+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ');
 if(layer!=='environment')return;
 renderLegend(s);$('layer-moment').textContent='ДЕНЬ '+two(v.day+1)+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ')+' · 3 РАЙОНА';
 const sun=solarAt(world.epoch,v.ms);
 for(const [i,point] of modelPoints.entries()){
  const info=regionWeather(s,i,environmentField,sun);point.dataset.tone=info.tone;
  point.querySelector('.point-val').textContent=info.valueText;
  const label=info.name+' · '+info.kind+'. '+(environmentField==='temperature'?'':OBSERVATION_FIELDS[environmentField].label+' '+info.valueText+'. ')+
   'Поверхность '+info.surfaceText+', '+info.phaseText.toLowerCase()+' '+info.localText+'. '+(s.hydrology?'Среда за суточный шаг ':'T шага ')+info.temperatureText;
  point.setAttribute('aria-label',label);point.title=label;point.setAttribute('aria-pressed',String(i===inspectRegion));
  point.dataset.surfaceC=String(info.surfaceC);point.dataset.mediumC=String(info.temperature);point.dataset.phase=info.phase;point.dataset.instant=String(v.ms);
 }
 const info=regionWeather(s,inspectRegion,environmentField,sun);
 $('inspect-region').value=String(inspectRegion);$('inspect-name').textContent=info.name;
 put('inspect-surface','Поверхность '+info.surfaceText+' · '+info.phaseText.toLowerCase()+' '+info.localText);
 $('inspect-temp').textContent=(s.hydrology?'Среда за суточный шаг ':'T шага ')+info.temperatureText;$('inspect-pressure').hidden=!s.hydrology;$('inspect-pressure').textContent=s.hydrology?'Давление '+info.pressureText:'—';
 $('inspect-water').textContent='Влажная площадь '+info.waterText;$('inspect-life').textContent='Жизнь '+info.lifeText;
 $('inspect-cause').textContent=environmentField==='temperature'?(s.hydrology?'Вода рассчитывается по среде за суточный шаг, с поправкой района, а не по моментной оценке поверхности. ':'Условная температура поверхности не подменяет температуру шага. ')+info.waterCause:
  environmentField==='water'?'Вода на полный шаг: '+signed(info.waterRate)+' п.п./сут. '+info.waterCause:
  environmentField==='ice'?(s.hydrology?'Лёд: '+info.valueText+'. '+info.waterCause:'Для выбранного момента нет учёта массы льда. Это неизвестное значение, не ноль.'):
  'Живой покров на полный шаг: '+signed(info.lifeRate)+' п.п./сут. '+info.lifeCause;
 renderRegionCaption();
}
function renderRegionCaption(){
 if(!lastView||layer!=='environment')return;
 const {s,v}=lastView,i=hoverRegion??inspectRegion,info=regionWeather(s,i,environmentField,solarAt(world.epoch,v.ms));
 const caption=$('region-caption');caption.dataset.region=String(i);caption.dataset.instant=String(v.ms);caption.dataset.preview=String(i!==inspectRegion);
 put('region-caption-name',info.numeral+' · '+info.name);
 put('region-caption-kind',(i===inspectRegion?'': 'Наведение · ')+info.kind);
 put('region-caption-surface',info.surfaceText);
 put('region-caption-light',info.phaseText+' '+info.localText);
 put('region-caption-step-label',s.hydrology?'Среда за шаг (24ч)':'T расчётного шага');
 put('region-caption-step',info.temperatureText);
 $('region-caption-focus').setAttribute('aria-label','Перейти к району '+info.name);
 $('region-caption-focus').title='Показать '+info.name+' в центре глобуса';
 $('region-caption-atlas').setAttribute('aria-label','Подробнее: '+SITES[inspectRegion].name+' — локальный атлас');
 $('region-caption-atlas').disabled=i!==inspectRegion;
}
function placeModelPoints(points){
 if(layer!=='environment')return;
 const scope=$('scope'),frame=scope.getBoundingClientRect();
 const obstacles=[];
 for(const id of ['region-caption','layer-switch','impact-point','fracture-point','map-scale','sun-clock','timeline','fullscreen-chrome','fullscreen-menu']){
  const e=$(id);if(!e||!e.getClientRects().length)continue;
  // Include impact point labels as independent overlays. The impact locator is
  // a separate fixed corner control and must also remain reachable.
  const label=id==='impact-point'||id==='fracture-point'?e.querySelector('.impact-marker-label'):null;
  for(const node of label?[e,label]:[e]){
   const b=node.getBoundingClientRect();if(b.bottom>frame.top&&b.top<frame.bottom&&b.right>frame.left&&b.left<frame.right)
    obstacles.push({left:b.left-frame.left,right:b.right-frame.left,top:b.top-frame.top,bottom:b.bottom-frame.top});
  }
 }
 const locator=scope.parentElement.querySelector('.impact-locator').getBoundingClientRect();
 obstacles.push({left:locator.left-frame.left,right:locator.right-frame.left,top:locator.top-frame.top,bottom:locator.bottom-frame.top});
 const placed=layoutRegionLabels(points,{width:frame.width,height:frame.height,obstacles,selected:inspectRegion});
 points.forEach((p,i)=>{
  const el=modelPoints[i],style=placed[i];el.hidden=!style.visible;
  if(style.visible){el.style.left=p.x+'px';el.style.top=p.y+'px';el.dataset.side=style.side;}
 });
 if(hoverRegion!==null&&!placed[hoverRegion].visible){hoverRegion=null;renderRegionCaption();}
}
function clearPole(){
 poleFocus=null;for(const id of ['pole-north','pole-south'])$(id).setAttribute('aria-pressed','false');
 $('pole-note').hidden=true;
}
function selectSite(i,scroll=false){
 if(!SITES[i])return;hoverRegion=null;globe?.clearProbe();activeSite=i;causeRegion=inspectRegion=hydroRegion=i;$('cause-region').value=String(i);$('inspect-region').value=String(i);
 clearPole();setImpactSelection(null);showState();
 $('globe-help').textContent=SITES[i].description;globe.focus(i);
 if(scroll&&document.fullscreenElement!==$('planet-observer')&&!$('planet-observer').classList.contains('is-expanded'))$('viewport').scrollIntoView({block:'center',behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
}
function setImpactSelection(selection){
 impactSelection=selection;
 $('impact-focus-top').setAttribute('aria-pressed',String(selection===IMPACT_SITE.id));
 $('impact-point').setAttribute('aria-pressed',String(selection===IMPACT_SITE.id));
 $('fracture-point').setAttribute('aria-pressed',String(selection===FRACTURE_SITE.id));
}
function placeImpact(projection){
 const impact=projection?.impact,fracture=projection?.fracture;
 const scope=$('scope'),w=scope.clientWidth;
 const separable=Boolean(impact?.visible&&fracture?.visible&&impact.diameterPx>=3&&Math.hypot(impact.x-fracture.x,impact.y-fracture.y)>=6);
 const mark=(id,p,show,left,close=false)=>{const el=$(id);el.hidden=!show;if(show){el.style.left=p.x+'px';el.style.top=p.y+'px';el.dataset.align=left?'left':'right';el.dataset.close=String(close);}};
 mark('impact-point',impact,Boolean(impact?.visible),separable||impact?.x>w*.65,impact?.diameterPx>=3);
 // On the wide view both real coordinates are only pixels apart. Promote
 // the second label only when the projected separation is usable.
 mark('fracture-point',fracture,Boolean(fracture?.visible&&(!impact?.visible||separable)),fracture?.x>w*.74,separable);
}
function selectImpact(target=IMPACT_SITE,scroll=false){
 if(!globe)return;activeSite=-1;clearPole();setImpactSelection(target.id);

 $('globe-help').textContent=defaultHelp;globe.clearProbe();selectLayer('world');globe.focusAt(target,MAX_ZOOM);
 $('globe').focus({preventScroll:true});
 if(scroll&&document.fullscreenElement!==$('planet-observer')&&!$('planet-observer').classList.contains('is-expanded'))$('viewport').scrollIntoView({block:'center',behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
}
function renderImpactPlans(){
 if(!impactReady||!lastView)return;const sun=solarAt(world.epoch,lastView.v.ms);
 for(const id of ['impact-detail-map']){
  const c=$(id);if(!c.getClientRects().length||c.clientWidth<=0)continue;
  const r=c.getBoundingClientRect();if(id==='impact-detail-map'&&c.dataset.scenario&&(r.bottom<=0||r.top>=innerHeight))continue;
  drawImpactInset(c,sun,{light:impactLight});
 }
}
function installContextMap(){
 const img=$('ctx-image'),map=$('ctx-map'),status=$('ctx-load-status'),canvas=$('ctx-view'),toggle=$('ctx-scenario-toggle');
 const buttons=['ctx-zoom-out','ctx-zoom-in','ctx-reset','ctx-focus-impact','ctx-focus-fracture','ctx-scenario-toggle'];let wanted=false;
 const onView=m=>{
  const ready=Boolean(m.rendered)||(m.reason==='canvas-unavailable'&&img.complete&&img.naturalWidth>0);
  map.dataset.state=ready?'ready':m.status==='error'?'error':'loading';map.dataset.detailState=m.status;map.dataset.tier=m.tier||'48m';
  status.hidden=ready;status.textContent=m.status==='error'?'Не удалось загрузить реальную карту. Схема рельефа остаётся в разделе первопричины.':'Загружаем реальную карту…';
  put('ctx-zoom',Math.round((m.zoom||1)*100)+'%');for(const id of buttons)$(id).disabled=!ready||!m.interactive;
  $('ctx-zoom-out').disabled=!ready||!m.interactive||m.zoom<=1.001;$('ctx-zoom-in').disabled=!ready||!m.interactive||m.zoom>=m.maxZoom-.001;
  const base=m.sourcePixelMetres||48,fine=m.finestPixelMetres||base;
  put('ctx-resolution',fine!==base?fine+'–'+base+' м/пиксель CTX':base+' м/пиксель CTX');
  const coverage=Number.isFinite(m.coverage)?Math.round(100*m.coverage):null;
  put('ctx-detail-status',!ready?(m.status==='error'?'Карта недоступна.':'Загрузка обзорной карты.'):'CTX · '+(m.reason==='canvas-unavailable'?'Интерактивная отрисовка недоступна; сохранён реальный обзор 48 м/пиксель.':m.status==='loading'?'Подгружается детализация; пока показан доступный слой.':m.status==='partial'?'Часть кадра на более грубом уровне; детализация ограничена покрытием или загрузкой.':m.status==='error'?'Новый слой недоступен; сохранён обзор.':'Фактически показанный уровень: '+(fine!==base?fine+'–'+base:base)+' м/пиксель.')+(m.requestedPixelMetres<48&&coverage!==null?' Целевой уровень '+m.requestedPixelMetres+' м: '+coverage+'% кадра.':''));
  put('ctx-viewport-km',Number.isFinite(m.viewportKm)?'Ширина вида ≈ '+fmt(m.viewportKm,m.viewportKm<10?2:1)+' км.':'');
  wanted=Boolean(m.scenarioEnabled);map.dataset.scenario=String(wanted);map.dataset.scenarioState=m.scenarioStatus||'off';map.dataset.scenarioRendered=String(Boolean(m.scenarioRendered));toggle.setAttribute('aria-pressed',String(wanted));
  $('ctx-art-badge').hidden=!m.scenarioRendered;
  put('ctx-scenario-status',!wanted?(m.reason==='base-error'?'Модель недоступна без реальной карты':'Выключена · только реальные снимки'):m.scenarioStatus==='loading'?'Загрузка художественного слоя…':m.scenarioStatus==='error'?'Слой недоступен · сохранены снимки':m.scenarioRendered?'Включена · AI-сценарий':'Включена · кратер вне кадра');
  const width=canvas.clientWidth,height=canvas.clientHeight,showScenario=wanted&&m.scenarioStatus==='ready';
  for(const [id,p] of [['ctx-impact-marker',m.impact],['ctx-fracture-marker',m.fracture],['ctx-observed-fissure',m.observedFissure]]){
   const el=$(id);el.hidden=!ready||!showScenario||!p?.visible||width<=0||height<=0;
   if(!el.hidden){
    el.style.left=(100*p.x/width)+'%';el.style.top=(100*p.y/height)+'%';
    const preferred=id==='ctx-observed-fissure'?(p.x>width*.73?'left':'right'):(p.x>width*.42?'left':'right'),labelWidth=el.querySelector('b').offsetWidth+13;
    const leftRoom=p.x,rightRoom=width-p.x;el.dataset.labelSide=preferred==='right'&&rightRoom<labelWidth&&leftRoom>rightRoom?'left':preferred==='left'&&leftRoom<labelWidth&&rightRoom>leftRoom?'right':preferred;
   }
  }
  const trace=$('ctx-observed-trace'),traceHidden=!ready||!showScenario||!m.observedTrace?.length||width<=0||height<=0;trace.toggleAttribute('hidden',traceHidden);
  if(!traceHidden){trace.setAttribute('viewBox','0 0 '+width+' '+height);$('ctx-observed-trace-path').setAttribute('d',m.observedTrace.map((p,i)=>(i?'L':'M')+p.x.toFixed(2)+' '+p.y.toFixed(2)).join(' '));}
  if(ready&&m.kmPerCssPixel>0){const bar=m.zoom<=1.001?{label:'10 км',pixels:10/m.kmPerCssPixel,distanceKm:10}:scaleBarFor(m.kmPerCssPixel,Math.min(84,width*.25));if(bar){$('ctx-scale').style.width=(bar.pixels+14)+'px';put('ctx-scale-text',bar.label);$('ctx-scale').setAttribute('aria-label',bar.label+' в проекции');$('ctx-scale').dataset.km=String(bar.distanceKm);}}
 };
 const viewer=makeContextViewer({canvas,baseImage:img,scenarioOnOpen:true,onView});
 $('ctx-zoom-out').onclick=()=>viewer.zoom(-1);$('ctx-zoom-in').onclick=()=>viewer.zoom(1);$('ctx-reset').onclick=()=>viewer.reset();
 $('ctx-focus-impact').onclick=()=>viewer.focus(IMPACT_SITE);$('ctx-focus-fracture').onclick=()=>viewer.focus(OBSERVED_FISSURE_SITE);
 toggle.onclick=()=>{const next=!wanted;if(viewer.setScenario(next)){wanted=next;toggle.setAttribute('aria-pressed',String(next));}};
 function resetScenarioUi(on=false){wanted=on;toggle.disabled=true;toggle.setAttribute('aria-pressed',String(on));map.dataset.scenario=String(on);map.dataset.scenarioState=on?'loading':'off';map.dataset.scenarioRendered='false';for(const id of ['ctx-art-badge','ctx-impact-marker','ctx-fracture-marker','ctx-observed-fissure','ctx-observed-trace'])$(id).setAttribute('hidden','');put('ctx-scenario-status',on?'Загрузка художественного слоя…':'Выключена · только реальные снимки');}
 $('impact-dialog').addEventListener('close',()=>{viewer.close();resetScenarioUi();});
 return ()=>{resetScenarioUi(true);map.dataset.state='loading';status.hidden=false;status.textContent='Загружаем реальную карту…';requestAnimationFrame(()=>{if($('impact-dialog').open)viewer.open();});};
}
function installImpact(){
 const ids=['impact-focus-top','impact-focus','world-impact-focus','impact-point','fracture-point','impact-plan-open'];
 for(const id of ids)$(id).disabled=false;
 for(const id of ['impact-focus','world-impact-focus'])$(id).onclick=()=>selectImpact(IMPACT_SITE,true);
 $('impact-focus-top').onclick=$('impact-point').onclick=()=>selectImpact(IMPACT_SITE);
 $('fracture-point').onclick=()=>selectImpact(FRACTURE_SITE);
 setImpactSelection(null);
 const buttons=[...document.querySelectorAll('[data-impact-light]')];
 for(const b of buttons)b.onclick=()=>{impactLight=b.dataset.impactLight;for(const x of buttons)x.setAttribute('aria-pressed',String(x.dataset.impactLight===impactLight));renderImpactPlans();};
 const dialog=$('impact-dialog'),open=$('impact-plan-open'),openContextMap=installContextMap();
 open.onclick=()=>{if(!dialog.open){dialog.showModal();openContextMap();}};
 $('impact-dialog-close').onclick=()=>dialog.close();dialog.addEventListener('close',()=>open.focus({preventScroll:true}));
 impactReady=true;
 const diagram=$('impact-detail');diagram.addEventListener('toggle',()=>{if(diagram.open)requestAnimationFrame(renderImpactPlans);});
 for(const link of document.querySelectorAll('a[href="#impact-detail"]'))link.addEventListener('click',()=>{diagram.open=true;requestAnimationFrame(renderImpactPlans);});
 if(location.hash==='#impact-detail'){diagram.open=true;requestAnimationFrame(renderImpactPlans);}
 if('ResizeObserver' in window){const ro=new ResizeObserver(()=>renderImpactPlans());ro.observe($('impact-detail-map'));}
 if('IntersectionObserver' in window){const io=new IntersectionObserver(entries=>{if(entries.some(e=>e.isIntersecting))renderImpactPlans();});io.observe($('impact-detail-map'));}
 renderImpactPlans();
}
function selectLayer(next){
 if(!['world','elevation','thermal','environment'].includes(next)||!globe)return;layer=next;
 for(const b of layerButtons)b.setAttribute('aria-pressed',String(b.dataset.layer===layer));
 $('world-tools').hidden=layer!=='world';$('height-tools').hidden=layer!=='elevation';$('thermal-tools').hidden=layer!=='thermal';$('environment-tools').hidden=layer!=='environment';$('model-points').hidden=layer!=='environment';$('region-caption').hidden=layer!=='environment';hoverRegion=null;
 document.querySelector('.layer-slot').scrollTop=0;
 if(layer==='environment'&&activeSite>=0)inspectRegion=activeSite;
 globe.setLayer(layer);detailLabel();if(lastView)renderObservation(lastView.s,lastView.v);globe.refresh();
}
function installObservation(){
 for(const button of layerButtons){button.disabled=false;button.onclick=()=>selectLayer(button.dataset.layer);}
 $('environment-field').disabled=false;$('environment-field').onchange=e=>{environmentField=e.target.value;if(lastView)renderObservation(lastView.s,lastView.v);};
 $('inspect-region').disabled=false;$('inspect-region').value=String(inspectRegion);$('inspect-region').onchange=e=>selectSite(Number(e.target.value));
 $('region-caption-focus').onclick=()=>selectSite(hoverRegion??inspectRegion);
 $('region-caption-atlas').onclick=async()=>{
  const i=inspectRegion;
  if(layer!=='environment'||hoverRegion!==null&&hoverRegion!==i)return;
  if(hydroRegion!==i)hydroButtons[i]?.click();
  await exitGlobeFullscreen();
  if(document.fullscreenElement===$('planet-observer')||$('planet-observer').classList.contains('is-expanded'))return;
  regionalAtlasUI?.open();
 };
 modelPoints.forEach((b,i)=>{
  b.disabled=false;b.onclick=()=>selectSite(i);
  b.addEventListener('pointerenter',e=>{if(e.pointerType!=='touch'){hoverRegion=i;renderRegionCaption();}});
  b.addEventListener('pointerleave',()=>{if(hoverRegion===i){hoverRegion=null;renderRegionCaption();}});
  b.addEventListener('focus',()=>{hoverRegion=i;renderRegionCaption();});
  b.addEventListener('blur',()=>{if(hoverRegion===i){hoverRegion=null;renderRegionCaption();}});
 });
 for(const key of ['north','south']){
  const b=$('pole-'+key);b.disabled=false;b.onclick=()=>{
   activeSite=-1;setImpactSelection(null);
   clearPole();poleFocus=key;b.setAttribute('aria-pressed','true');$('pole-note').hidden=false;
   renderPoleContext(key);requestIceContext();
   $('globe-help').textContent=defaultHelp;globe.focusAt(POLAR_TARGETS[key],1.7);
  };
 }
}

// Evidence describes a real region, not a measured stock at our exact column.
const waterEvidence=[
 {text:'В Хаосе Кандор нейтронный прибор FREND обнаружил повышенное содержание водорода. По этому сигналу нельзя однозначно отличить лёд от воды, связанной в минералах, и распространить результат на весь каньон.',label:'Данные ExoMars / ESA',url:'https://www.esa.int/ESA_Multimedia/Images/2021/12/ExoMars_Trace_Gas_Orbiter_maps_water-rich_region_of_Valles_Marineris'},
 {text:'На восточной окраине Эллады радар SHARAD обнаружил под слоем обломков структуры, согласующиеся с залежами водяного льда. Это не измерение запаса на дне впадины в нашей точке.',label:'Радарное исследование / Science',url:'https://pubmed.ncbi.nlm.nih.gov/19023078/'},
 {text:'Орбитальные камеры и спектрометр зафиксировали утренний водяной иней в кальдере Олимпа. Тонкий слой на поверхности не сообщает, сколько льда скрыто под грунтом.',label:'Наблюдения кальдеры / Nature Geoscience',url:'https://www.nature.com/articles/s41561-024-01457-7'}
];
let hydroRegion=1,profileSelection='',evidenceSelection=-1,groundSectionUI=null,surfaceObserverUI=null,regionalAtlasUI=null;
const hydroButtons=[...document.querySelectorAll('#hydro-sites button')];
const put=(id,value)=>{const el=$(id);if(el.textContent!==value)el.textContent=value;};
const flowRows=[
 ['melt','Таяние · лёд → жидкость'],['freeze','Замерзание · жидкость → лёд'],
 ['sublimation','Сублимация · лёд → пар'],['deposition','Осаждение инея · пар → лёд'],
 ['evaporation','Испарение · жидкость → пар'],['condensation','Конденсация · пар → жидкость']
];
const physicsRows=[
 ['ground','Температура грунта'],['forcing','Температура окружающей среды'],['pressure','Общее давление у поверхности'],['vaporP','Вклад водяного пара в давление'],['melt','Условный порог таяния смеси'],
 ['pore','Жидкость в порах'],['exposed','Открытая жидкость'],['salt','Соль, всего в колонке'],['dissolved','Из неё в растворе'],['aw','Активность воды в растворе']
];
const energyRows=[
 ['exchange','Теплообмен со средой за шаг'],['latent','Смена фаз: поглощение (+) или выделение (−) тепла'],['sensible','Изменение тепла грунта за шаг'],['phaseAbsorbed','Поглощено фазами'],['phaseReleased','Выделено фазами'],['closure','Невязка баланса']
];
let iceContextData=null,iceContextPromise=null,iceContextFailed=false;
function renderPoleContext(key){
 const target=POLAR_TARGETS[key];if(!target||poleFocus!==key)return;
 const p=iceContextData?iceContextAt(iceContextData,target.lat,target.lon):null;
 const farLat=key==='north'?89.8:-89.8,far=iceContextData?iceContextAt(iceContextData,farLat,0).polar:null;
 put('pole-note',target.name+' — географический ориентир. '+(p?(p.polar?'В отмеченной точке USGS: '+p.polar.label+'. ':'В этой точке ледовая геологическая единица не выделена, что не исключает лёд. ')+(far?'Отдельно, у '+coordinateText(farLat,0)+': '+far.label+'. ':'')+(p.waterEquivalent?'GRS: '+fmt(p.waterEquivalent.wtPct,2)+'% массы H₂O-экв. ':'GRS: нет оценки. '):'')+'Геологическая карта статична; запасы и таяние льда модель не рассчитывает.');
}
function renderIceContext(){
 const box=$('ice-context'),status=$('ice-context-status');if(!box.open)return;
 box.dataset.state=iceContextData?'ready':iceContextFailed?'error':'loading';
 $('ice-context-data').hidden=!iceContextData;status.hidden=Boolean(iceContextData);
 if(!iceContextData){put('ice-context-status',iceContextFailed?'Справочная карта недоступна. Закройте и снова откройте раздел для повторной попытки.':'Загружаем справочные данные USGS и GRS…');return;}
 const site=SITES[hydroRegion],p=iceContextAt(iceContextData,site.lat,site.lon),g=p.waterEquivalent;
 put('ice-grs-value',g?fmt(g.wtPct,2)+' ± '+fmt(g.sigmaWithCorrectionWtPct,2)+'% массы':'не оценён');
 put('ice-grs-area',g?'Ячейка '+coordinateText(g.centerLat,g.centerLon)+' · '+g.cellDeg+'° × '+g.cellDeg+'°, сглаживание ≈ '+g.smoothingDeg+'°. Неопределённость включает ошибки коррекции.':'В этой ячейке оценка GRS недоступна; это не нулевая концентрация.');
 put('ice-polar-unit',p.polar?p.polar.unit+' · '+p.polar.label:'ледовая единица не выделена');
 put('ice-polar-detail',p.polar?p.polar.detail:'Эта геологическая карта не выделяет здесь одну из выбранных полярных ледосодержащих единиц. Это не опровергает присутствие подповерхностного льда.');
}
function requestIceContext(){
 if(iceContextData){renderIceContext();if(poleFocus)renderPoleContext(poleFocus);return;}
 if(iceContextPromise)return;
 iceContextFailed=false;renderIceContext();
 iceContextPromise=loadIceContext().then(data=>{iceContextData=data;}).catch(()=>{iceContextFailed=true;}).finally(()=>{iceContextPromise=null;renderIceContext();if(poleFocus)renderPoleContext(poleFocus);});
}
const rowNodes=new Map();
function setupRows(id,rows){
 const fragment=document.createDocumentFragment(),nodes={};
 for(const [key,label] of rows){
  const row=document.createElement('div'),name=document.createElement('dt'),output=document.createElement('dd');
  name.textContent=label;output.textContent='—';row.append(name,output);fragment.append(row);nodes[key]=output;
 }
 $(id).replaceChildren(fragment);rowNodes.set(id,nodes);
}
function values(id,entries={}){
 for(const [key,el] of Object.entries(rowNodes.get(id)||{})){const next=entries[key]??'—';if(el.textContent!==next)el.textContent=next;}
}
const quantityFormat=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:4});
// Small, nonzero masses never round down to a displayed zero.
const numberText=x=>!Number.isFinite(x)?'—':x===0?'0':Math.abs(x)<.000001?x.toExponential(1).replace('.',',').replace(/e([+-]?\d+)$/,(_,e)=>'×10'+String(Number(e)).replace(/[0-9-]/g,v=>v==='-'?'⁻':'⁰¹²³⁴⁵⁶⁷⁸⁹'[Number(v)])):quantityFormat.format(x).replace('-','−');
const withUnit=(x,unit)=>Number.isFinite(x)?numberText(x)+' '+unit:'—';
function renderTerrain(){
 const site=SITES[hydroRegion],key=site.id+':'+heightMapState;
 if(key===profileSelection)return;profileSelection=key;
 const set=(id,attr,value)=>$(id).setAttribute(attr,value);
 if(!globe||heightMapState!=='ready'){
  put('transect-note',heightMapState==='error'?'Данные MOLA недоступны. На водный баланс это не влияет.':'При открытии участка загружается профиль MOLA.');
  put('hydro-relief-value','—');set('transect-line','d','');set('transect-fill','d','');set('transect-marker','visibility','hidden');return;
 }
 const samples=Array.from({length:17},(_,j)=>globe.terrainAt(site.lat,site.lon-4+j*.5));
 if(!samples.every(Number.isFinite))return;
 const y=m=>9+(24000-m)*88/32000;
 const path=samples.map((m,j)=>(j?'L':'M')+(37+314*j/16).toFixed(2)+' '+y(m).toFixed(2)).join(' ');
 set('transect-line','d',path);set('transect-fill','d',path+' L351 97 L37 97 Z');
 set('transect-marker','cy',String(y(samples[8])));set('transect-marker','visibility','visible');
 const km=samples[8]/1000,height=(km>0?'+':'')+fmt(km,1)+' км';
 put('hydro-relief-value',height+' в точке');
 put('transect-title','Высота рельефа с запада на восток, '+site.name+'. В центре: '+height+' относительно ареоида.');
 put('transect-note','С запада на восток: 4° долготы по обе стороны от точки. Шкала высоты общая для трёх профилей; это рельеф, не толщина льда.');
}
// One set of rows, widths and units for both the initial assumption and the
// dated balance. Never pass the initial basis on to observations/comparisons.
// The proportional bar stays honest when a tiny vapour share is sub-pixel.
// State the same mass once in human-sized units rather than enlarging the bar.
const traceMass=x=>x>0&&x<.0001?withUnit(1e6*x,'мг/м²'):withUnit(1000*x,'г/м²');
const stockCaption=total=>'Всего H₂O: '+withUnit(total,'кг/м²')+'. Фазы ниже в кг/м², значения округлены.';
function showPhases(stock){
 for(const phase of ['ice','liquid','vapor']){
  const x=stock?.[phase],total=stock?.total;
  put('hydro-'+phase,numberText(x));
  // Tiny sublimation can leave rounded ice at 24 while vapour is nonzero.
  $('hydro-'+phase).title=Number.isFinite(x)?x.toLocaleString('ru-RU',{maximumSignificantDigits:12})+' кг/м²':'Для этого снимка нет числа';
  const bar=document.querySelector('.phase-bar [data-phase="'+phase+'"]');
  bar.style.width=(total>0&&Number.isFinite(x)?Math.max(0,Math.min(100,x/total*100)):0)+'%';
 }
}
function renderHydrology(s,v){
 const i=hydroRegion,site=SITES[i],actual=s.hydrology?.sites?.[i],retro=waterReplay?.column(s,i),h=actual??retro,area=observation(s,i,'water');
 const initial=waterBasis[site.id],airEstimate=scenarioPreview(s,v);
 const localEstimate=retro?.diagnostics.localPressureMbar??(initial&&airEstimate?nearSurfacePressure(s.pressure,s.temp,COLUMN_HEIGHT_M[site.id],airEstimate.meanMolarMass):null);
 $('subsurface').dataset.record=actual?'balance':retro?'reconstruction':initial?'initial':'profile';
 put('hydro-preview',retro?'≈ Ретроспективный расчёт':h?'ФАЗЫ В ВЫБРАННЫЙ МОМЕНТ':initial?'ИСХОДНОЕ СОСТОЯНИЕ · ДО ГЛАВЫ '+initial.rule:'ФАЗЫ НЕ РАЗДЕЛЯЛИСЬ');
 put('preview-ice',withUnit(initial?.ice,'кг/м²'));
 put('preview-salt',withUnit(initial?.salt,'кг/м²'));
 put('preview-local-pressure',retro?'Давление у поверхности: ≈ '+withUnit(localEstimate,'мбар')+'. Для пересчёта по высоте принято приближение CO₂, без восстановления состава старой атмосферы.':localEstimate!=null?'Оценка давления у поверхности: ≈ '+withUnit(localEstimate,'мбар')+'. Использованы атмосферная смесь, температура и высота точки MOLA.':'');
 groundSectionUI?.sync(actual,site,v);
 surfaceObserverUI?.sync(s,site,i,v);
 regionalAtlasUI?.sync(s,site,i,v);
 renderChemistry(s,v,i,initial,retro);
 if(evidenceSelection!==i){
  evidenceSelection=i;const evidence=waterEvidence[i];
  put('hydro-kind',site.kind);put('hydro-coord',coordinateText(site.lat,site.lon));put('hydro-name',site.name);
  put('hydro-evidence',evidence.text);put('hydro-source',evidence.label+' ↗');$('hydro-source').href=evidence.url;
  for(const [j,b] of hydroButtons.entries())b.setAttribute('aria-pressed',String(i===j));renderTerrain();renderIceContext();
 }
 put('hydro-time','ДЕНЬ '+two(v.day+1)+' · '+(v.mode==='live'?'СЕЙЧАС':'АРХИВ'));
 put('hydro-step-label','Полный расчётный шаг дня '+(s.day+1)+' (24 ч модели); фазовые переносы в кг/м², не прирост с начала видимых суток.');
 put('hydro-early-summary',(actual?'Влажная площадь колонки: ':'Влажная площадь района: ')+area.waterText+(retro?' · воздух у колонки по оценке: '+fmt(retro.diagnostics.localTempC,1)+' °C':' · воздух района: '+area.temperatureText)+'.');
 const boundary=$('hydro-method-note');boundary.hidden=!waterReplay||(!retro&&s.day!==1);
 if(!boundary.hidden)put('hydro-method-note',retro?'В первом дне сохранялись погода и влажная площадь, но не массы фаз. Здесь они оценены по той погоде, если считать от исходного льда. На начало дня 02 этот расчёт не переносится.':
   'К концу дня 01 отдельная оценка давала ≈ '+traceMass(waterReplay.endVapor(i))+' пара. С начала дня 02 основной баланс стартовал с нуля пара. Это граница учёта, а не выпадение инея.');
 if(!h){
  put('hydro-stock-intro',initial?stockCaption(initial.total):'Массы фаз не заданы. Из процента влажной площади их восстановить нельзя.');
  showPhases(initial);
  put('hydro-reason',initial?'Весь запас задан льдом. Это старт колонки, не замер в выбранный час: до главы '+initial.rule+' фазы не считались.':'Для этой истории запас и переходы между фазами не заданы. Прочерк не означает ноль.');
  values('hydro-flows');values('hydro-energy');values('hydro-physics',{forcing:area.temperatureText,pressure:localEstimate!=null?'≈ '+withUnit(localEstimate,'мбар'):'—',salt:initial?withUnit(initial.salt,'кг/м²')+' · исходное':'—'});
  put('hydro-gates',initial&&area.water===0&&s.sites[i].life===0?'На старте жидкой фазы нет. Доступность веществ и энергии не оценена; воспроизводящаяся линия не подтверждена.':'Влажная площадь не подтверждает наличие жидкого раствора. Доступность веществ и энергии не оценена; воспроизводящаяся линия не подтверждена.');
  return;
 }
 const d=h.diagnostics||{},f=h.flows||{},energy=h.energy||{},r=h.readiness||{},total=h.ice+h.liquid+h.vapor;
 put('hydro-stock-intro',stockCaption(total));
 showPhases({ice:h.ice,liquid:h.liquid,vapor:h.vapor,total});
 const note=d.reason||'Перенос ограничен запасом вещества и тепла.';
 put('hydro-reason',retro?'Здесь лёд переходит сразу в водяной пар, не тая. К выбранному моменту в паре ≈ '+traceMass(h.vapor)+'. Жидкой воды нет.':note+
  (h.vapor>0&&h.vapor<.01?' Сейчас в паре '+traceMass(h.vapor)+'.':''));
 values('hydro-flows',Object.fromEntries(flowRows.map(([key])=>[key,numberText(f[key])])));
 values('hydro-physics',{
  ground:withUnit(h.groundTempC,'°C'),forcing:withUnit(d.localTempC,'°C'),pressure:withUnit(d.localPressureMbar,'мбар'),vaporP:withUnit(d.vaporPartialMbar,'мбар'),
  melt:withUnit(d.meltPointC,'°C'),pore:withUnit(d.poreRetainedKgM2,'кг/м²'),exposed:withUnit(d.exposedLiquidKgM2,'кг/м²'),salt:withUnit(d.saltTotal,'кг/м²'),dissolved:withUnit(d.saltDissolved,'кг/м²'),
  aw:Number.isFinite(d.waterActivity)?numberText(d.waterActivity):'не определена'
 });
 const audit=auditWaterHeat(h,site.id);
 values('hydro-energy',{exchange:withUnit(energy.boundaryHeatMJ,'МДж/м²'),
  latent:withUnit(energy.latentHeatMJ,'МДж/м²'),sensible:withUnit(energy.sensibleHeatMJ,'МДж/м²'),phaseAbsorbed:withUnit(audit.phaseAbsorbedJm2,'Дж/м²'),phaseReleased:withUnit(audit.phaseReleasedJm2,'Дж/м²'),closure:Math.abs(audit.closureJm2)<1e-6?'≈ 0 Дж/м²':withUnit(audit.closureJm2,'Дж/м²')});
 put('hydro-gates',(r.waterPresent?'Есть жидкая фаза.':'Заметной жидкой фазы нет.')+
  (r.chemistryAssessed?' Химическая среда оценена.':' Доступность питательных веществ не установлена.')+
  (r.energyAssessed?' Источник энергии оценён.':' Полезная энергия не оценена.')+
  (r.replicatorObserved?' Подтверждено самовоспроизведение.':' Свидетельств самовоспроизведения нет.'));
}
function installPolarLab(){
 const panel=$('polar-lab'),select=$('polar-scenario'),loading=$('polar-loading');
 const signedValue=(x,n)=>(x>0?'+':'')+fmt(x,n);
 const explanations={
  opposed:'Одному полюсу заданы условия для сублимации, другому для осаждения. На давление влияет разность двух потоков, а не только потеря льда первым полюсом.',
  'stock-limited':'На прогреваемом полюсе мало льда. Одного тепла недостаточно: когда условный запас кончается, сублимировать больше нечему.',
  'no-energy':'Тепло для фазовых переходов не подводится и не отводится. Даже если температура допускает переход, в этом опыте CO₂ не перемещается.'
 };
 let model=null;
 function render(){
  const q=model.polarExchangeScenario(select.value),trillion=n=>fmt(n/1e12,4)+' трлн кг',heat=n=>signedValue(n/1e18,4)+' ЭДж';
  put('polar-explanation',explanations[q.id]||'Условия заданы отдельно для каждого полюса.');
  for(const [id,p] of [['north',q.north],['south',q.south]]){
   const f=p.netToAirKg;put('polar-'+id,Math.abs(f)===0?'Нет переноса':trillion(Math.abs(f))+(f>0?' в воздух':' из воздуха в лёд'));
  }
  put('polar-delta',signedValue(q.deltaPressureMbar,6)+' мбар');
  put('polar-total',fmt(q.openingPressureMbar,6)+' → '+fmt(q.closingPressureMbar,6)+' мбар');
  const rows=document.createDocumentFragment(),row=(term,value)=>{
   const div=document.createElement('div'),dt=document.createElement('dt'),dd=document.createElement('dd');
   dt.textContent=term;dd.textContent=value;div.append(dt,dd);rows.append(div);
  };
  for(const [place,p] of [['Север',q.north],['Юг',q.south]]){
   row(place+': сухой лёд до и после шага',fmt(p.openingIceKg/1e12,4)+' → '+trillion(p.closingIceKg));
   row(place+': заданный поток тепла',signedValue(p.netFluxWm2,2)+' Вт/м²');
   row(place+': скрытая теплота / остаток бюджета',heat(p.latentUsedJ)+' / '+heat(p.unusedHeatJ));
  }
  row('Парциальное давление CO₂ в смеси',fmt(q.openingCo2PartialMbar,6)+' → '+fmt(q.closingCo2PartialMbar,6)+' мбар');
  $('polar-audit-rows').replaceChildren(rows);
 }
 panel.addEventListener('toggle',async()=>{
  if(!panel.open||['loading','ready'].includes(panel.dataset.state))return;
  panel.dataset.state='loading';
  try{
   model=await import('./polar-exchange.js');
   select.replaceChildren(...model.POLAR_SCENARIOS.map(x=>new Option(x.title,x.id)));select.value='opposed';
   select.onchange=render;render();loading.hidden=true;$('polar-experiment').hidden=false;panel.dataset.state='ready';
  }catch{panel.dataset.state='error';loading.hidden=false;loading.textContent='Не удалось загрузить пример. Закройте и снова откройте его, чтобы повторить.';}
 });
}
function installHydrology(){
 groundSectionUI=installGroundSection();
 surfaceObserverUI=installSurfaceObserver({world,seek:seekSnapshot});
 regionalAtlasUI=installRegionalAtlas({selectRegion:i=>hydroButtons[i]?.click()});
 for(const id of ['surface-open-atlas']){
  $(id).addEventListener('click',e=>{e.preventDefault();regionalAtlasUI?.open();});
 }
 $('ice-context').addEventListener('toggle',()=>{if($('ice-context').open)requestIceContext();});
 setupRows('hydro-flows',flowRows);setupRows('hydro-energy',energyRows);setupRows('hydro-physics',physicsRows);
 for(const [i,b] of hydroButtons.entries()){b.disabled=false;b.onclick=()=>{
   hydroRegion=i;if(lastView)renderHydrology(lastView.s,lastView.v);globe?.requestHeights();
 };}
}
function requestTransect(){
 if(!globe)return;profileSelection='';renderTerrain();
 if(!('IntersectionObserver' in window)){globe.requestHeights();return;}
 const observer=new IntersectionObserver(entries=>{if(entries.some(e=>e.isIntersecting)){globe.requestHeights();observer.disconnect();}},{rootMargin:'150px'});
 observer.observe($('subsurface'));
}

const stampFormat=new Intl.DateTimeFormat('ru-RU',{day:'2-digit',month:'2-digit',year:'numeric',hour:'2-digit',minute:'2-digit',timeZone:'UTC'});
function timestamp(modelMs){return stampFormat.format(observationClock.firstUtc(modelMs))+' UTC';}
function clock(age){const sec=Math.min(86399,Math.max(0,Math.floor((age-Math.floor(age))*86400)));
 return two(Math.floor(sec/3600))+':'+two(Math.floor(sec/60)%60)+':'+two(sec%60);}
function timelineView(v){
 const archive=v.mode!=='live',maxSec=Math.max(0,Math.floor(v.total/1000)),text='ДЕНЬ '+two(v.day+1)+' · '+timestamp(v.ms);
 // Both sets of controls render the same cursor. The dock has no clock,
 // playback state, or history of its own.
 for(const prefix of ['archive','dock']){
  const control=key=>$(prefix+'-'+key),range=control('range'),input=control('day');
  range.max=String(maxSec);range.value=String(Math.min(maxSec,Math.floor(v.age/1000)));range.setAttribute('aria-valuetext','День '+two(v.day+1)+' · '+timestamp(v.ms));range.disabled=maxSec===0;
  control('time').textContent=text;control('time').dateTime=new Date(observationClock.firstUtc(v.ms)).toISOString();control('time').dataset.modelMs=String(v.ms);control('time').title='День модели · реальная дата UTC по общим часам ×'+observationClock.rateAtModel(v.ms);
  control('age').textContent=v.total>=DAY?'ДЕНЬ '+two(v.lastDay+1):'СЕЙЧАС';
  input.max=String(v.lastDay+1);if(document.activeElement!==input)input.value=String(v.day+1);
  control('prev').disabled=v.age<=0;control('next').disabled=v.age>=v.total-1;
  control('now').disabled=!archive;control('play').disabled=v.total<=1;
  control('play-text').textContent=prefix==='dock'?(v.playing?'Ⅱ':'▶'):(v.playing?'Ⅱ Пауза':'▶ История');
  const playLabel=v.playing?'Пауза таймлапса':'Воспроизвести историю';control('play').setAttribute('aria-label',playLabel);control('play').title=playLabel;
  if(document.activeElement!==control('speed'))control('speed').value=String(v.speed);
  control('dot').classList.toggle('archive',archive);
 }
 $('timeline').dataset.archive=$('archive-dock').dataset.archive=String(archive);
 $('mode-label').dataset.archive=String(archive);
 $('origin').setAttribute('aria-pressed',String(archive&&v.age===0));$('live').setAttribute('aria-pressed',String(!archive));
}
function syncArchiveDock(){
 const dock=$('archive-dock'),original=$('timeline');if(!dock||!original)return;
 const fullscreen=Boolean(document.fullscreenElement)||document.body.classList.contains('mars-fullscreen');
 const visible=!fullscreen&&original.getBoundingClientRect().bottom<=0;
 if(dock.hidden===!visible)return;
 // If keyboard focus was in the dock when the inline archive returns,
 // retain its logical counterpart without dragging the viewport anywhere.
 const active=document.activeElement,focused=!visible&&dock.contains(active)?active.id.replace(/^dock-/,'archive-'):null;
 dock.hidden=!visible;
 if(focused)$(focused)?.focus({preventScroll:true});
}
function installArchiveDock(){
 let pending=false;const schedule=()=>{if(pending)return;pending=true;requestAnimationFrame(()=>{pending=false;syncArchiveDock();});};
 window.addEventListener('scroll',schedule,{passive:true});window.addEventListener('resize',schedule,{passive:true});
 document.addEventListener('fullscreenchange',schedule);
 if('ResizeObserver' in window){const ro=new ResizeObserver(schedule);ro.observe($('planet-observer'));ro.observe($('timeline'));}
 syncArchiveDock();
}
// During playback or scrubbing from a distant section, preceding lab blocks
// may legitimately change height when a chapter changes. Keep the section
// being read under the stationary dock rather than forcing a return to the
// globe, or retaining a scroll offset into the wrong section.
function dockAnchor(){
 const dock=$('archive-dock');if(dock.hidden)return null;
 const paper=document.querySelector('.paper'),edge=dock.getBoundingClientRect().bottom+12,x=Math.min(innerWidth-4,Math.max(4,paper.getBoundingClientRect().left+innerWidth*.45)),y=Math.min(innerHeight-2,edge);
 // Prefer the nearby section heading if it is entering the readable area.
 // Otherwise an outgoing table just above it might become shorter on rewind
 // and make the heading the visitor was approaching jump under the dock.
 const nearby=[...paper.querySelectorAll('section,details#about')].find(q=>{const r=q.getBoundingClientRect();return r.top>=edge-9&&r.top<=edge+Math.min(innerHeight*.26,185);});
 let el=nearby||document.elementFromPoint(x,y)?.closest('.paper article,.paper section,.paper details,footer');
 if(!el){el=[...paper.querySelectorAll('section,details')].find(q=>{const r=q.getBoundingClientRect();return r.top<=edge&&r.bottom>edge;});}
 if(!el)return null;
 const chain=[];while(el&&el!==paper){if(el.getClientRects().length){const r=el.getBoundingClientRect();chain.push({el,top:r.top,height:r.height});}el=el.parentElement?.closest('.paper article,.paper section,.paper details,footer');}
 return {chain,edge};
}
function retainDockAnchor(anchor){
 if(!anchor||$('archive-dock').hidden)return;
 const old=anchor.chain.find(({el})=>el.isConnected&&el.getClientRects().length);if(!old)return;
 const rect=old.el.getBoundingClientRect();
 // If the exact block became shorter than the reading position, retain its
 // last available line instead of scrolling past the next section.
 const desired=rect.height<old.height-1?Math.max(old.top,anchor.edge+25-rect.height):old.top,delta=rect.top-desired;
 if(Math.abs(delta)>1)window.scrollBy({top:delta,behavior:'instant'});
}
function seekSnapshot(ms){
 timeline.seek(ms,modelNow());showState();
}
function openJournalSnapshot(ms,key){
 if(!Number.isFinite(ms))return;
 selectedJournalKey=key;seekSnapshot(ms);
 $('journal-announcement').textContent='Открыт архивный снимок: '+timestamp(ms)+'. Показания на странице относятся к этому моменту.';
}
// The visible view and its two historical instruments must be ready before
// paint. A previous asynchronous archive request must never overwrite a later
// click. Keep the current rendered snapshot pinned while reading another shard.
let preparingView=null,queuedView=null;
function viewRanges(v){
 const head=Math.max(world.epoch,modelNow());
 return [[Math.max(world.epoch,v.ms-64*DAY),v.ms],[head,head]];
}
function showState(v=timeline.view(modelNow(),performance.now())){
 const ranges=viewRanges(v);
 if(preparingView){queuedView=v;return null;}
 const pending=world.prepare(ranges);
 if(pending){
  queuedView=v;preparingView=pending;
  $('timeline').setAttribute('aria-busy','true');$('archive-dock').setAttribute('aria-busy','true');$('mode-label').textContent='ЗАГРУЗКА';
  pending.then(()=>{
   preparingView=null;
   const next=queuedView;queuedView=null;
   // Re-read the current timeline, not a stale v, including clock rollback
   // and animation advancing during an asynchronous fetch.
   if(next)showState(timeline.view(modelNow(),performance.now()));
  }).catch(()=>{
   preparingView=null;queuedView=null;
   $('timeline').setAttribute('aria-busy','false');$('archive-dock').setAttribute('aria-busy','false');
   fallback('Не удалось восстановить историю. Обновите страницу.');
  });
  return null;
 }
 queuedView=null;world.pin(ranges);
 $('timeline').setAttribute('aria-busy','false');$('archive-dock').setAttribute('aria-busy','false');
 const sample=renderState(v);
 const cache=world.cacheStats;
 document.documentElement.dataset.checkpointMode=cache.mode;
 document.documentElement.dataset.checkpointReplayed=String(cache.replayed);
 document.documentElement.dataset.checkpointFrames=String(cache.retainedFrames);
 document.documentElement.dataset.checkpointHits=String(cache.hits);
 return sample;
}
function paintCurrentNumbers(s,v){
 const stage=STAGES[s.stage],archive=v.mode!=='live';
 $('stage-title').textContent=stage.name;$('stage-description').textContent=s.stage===0&&s.geology?(s.geology.gas===0&&s.geology.heat===0?'Глубинные запасы исчерпаны. Заметный живой покров утрачен или не сформировался.':'Заметного живого покрова пока нет. Изменения зависят от остатка глубинных запасов.'):stage.subtitle;$('chapter-index').textContent=stage.code;
 if(s.hydrology&&s.stage===1){put('stage-title','Локальная оттепель');put('stage-description','В одной из колонок появилась влажная поверхность. Что происходит за пределами этого квадратного метра, модель не устанавливает.');}
 put('water-label','Влажная площадь');
 put('metrics-note','Скорости «/сут» относятся к полному расчётному шагу дня '+(s.day+1)+' (24 ч модели), не к уже прошедшим часам. Влажная площадь и живой покров относятся к трём районам, а после перехода к фазовому учёту — к трём колонкам по 1 м². Это не доли всей планеты.');
 $('epoch-label').textContent=archive?'ЭПОХА НА СНИМКЕ':'ТЕКУЩАЯ ЭПОХА';
 $('temperature').textContent=fmt(s.temp,2);$('pressure').textContent=fmt(s.pressure,3);$('water').textContent=fmt(100*s.wet,2);$('life').textContent=fmt(100*s.living,2);$('oxygen').textContent=fmt(s.oxygenPct,4);
 $('temperature-delta').textContent=signed(s.daily.temperature)+' °C/сут';$('pressure-delta').textContent=signed(s.daily.pressure)+' мбар/сут';
 $('water-delta').textContent=signed(s.daily.waterPp)+' п.п./сут';$('life-delta').textContent=signed(s.daily.lifePp)+' п.п./сут';$('oxygen-delta').textContent=signed(s.daily.oxygenPct,6)+' п.п./сут';
 $('mini-temp').textContent=fmt(s.temp,2)+' °C';$('mini-pressure').textContent=fmt(s.pressure,3)+' мбар';$('mini-water').textContent='Вода '+fmt(100*s.wet,2)+'%';$('mini-life').textContent='Жизнь '+fmt(100*s.living,2)+'%';$('mini-oxygen').textContent='O₂ '+fmt(s.oxygenPct,4)+'%';
 $('day-label').textContent='ДЕНЬ '+two(1+s.day);$('mode-label').textContent=archive?'АРХИВ':'СЕЙЧАС';
 $('clock').textContent=clock(s.age);
}
function renderState(v){
 // Only publication/availability dates use real UTC; all planetary sampling uses v.ms.
 v={...v,utcMs:observationClock.asOfUtc(v.ms)};
 const anchor=dockAnchor();
 timelineView(v);const rate=observationClock.rateAtModel(v.ms);put('world-clock-rate','Мир ×'+rate+' · 1 реальный день = '+rate+' сут. модели');const s=world.sample(v.ms);lastRefresh=performance.now();
 paintCurrentNumbers(s,v);
 globe?.update(s.sites,{drawRegionalPatches:!s.hydrology});
 causeView(s,causeRegion,document,waterBasis[SITES[causeRegion].id]);renderEnergy(s,v);renderObservation(s,v);renderAtmosphere(s,v);renderHydrology(s,v);globe?.setClimate(s.temp,s.pressure);globe?.setInstant(v.ms);renderImpactPlans();
 (journalUI??=createJournalRenderer({host:$('entries'),menu:$('fullscreen-journal'),timestamp,now:modelNow,toUtc:observationClock.firstUtc})).update(world,v,s,selectedJournalKey);
 cycleUI?.sync(s,v);intervalUI?.sync(v.ms,s,v.mode);comparison?.sync(v.ms);retainDockAnchor(anchor);return s;
}
function installTimeline(){
 const update=action=>{action(modelNow(),performance.now());showState();};
 for(const id of ['origin','live','cause-region'])$(id).disabled=false;
 $('entries').addEventListener('click',e=>{
  const btn=e.target.closest('button.journal-jump');if(!btn)return;
  openJournalSnapshot(Number(btn.dataset.ms),btn.dataset.journalKey);
 });
 $('origin').onclick=()=>update(now=>timeline.seek(world.epoch,now));
 $('live').onclick=()=>update(now=>timeline.live(now));
 for(const prefix of ['archive','dock']){
  const control=key=>$(prefix+'-'+key),input=control('day');
  for(const key of ['play','speed','day'])control(key).disabled=false;
  control('now').onclick=()=>update(now=>timeline.live(now));
  control('range').oninput=e=>update(now=>timeline.seekSeconds(Number(e.target.value),Number(e.target.max),now));
  control('prev').onclick=()=>update((now,p)=>timeline.stepDay(-1,now,p));
  control('next').onclick=()=>update((now,p)=>timeline.stepDay(1,now,p));
  control('play').onclick=()=>update((now,p)=>{if(timeline.view(now,p).playing)timeline.pause(now,p);else timeline.play(now,p);});
  control('speed').onchange=e=>update((now,p)=>timeline.setSpeed(Number(e.target.value),now,p));
  const jump=()=>{const n=Number(input.value);if(!Number.isFinite(n)||n<1){input.value=String(timeline.view(modelNow(),performance.now()).day+1);return;}update(now=>timeline.jumpDay(n-1,now));input.value=String(timeline.view(modelNow(),performance.now()).day+1);};
  input.onchange=jump;input.onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();jump();}};
 }
 installArchiveDock();
 $('cause-region').onchange=e=>{causeRegion=Number(e.target.value);showState();};
}
const startupDelay=ms=>new Promise(r=>setTimeout(r,ms));
function deadline(p,ms){return new Promise((resolve,reject)=>{const timer=setTimeout(()=>reject(Error('Карта не ответила вовремя')),ms);p.then(v=>{clearTimeout(timer);resolve(v)},e=>{clearTimeout(timer);reject(e)})})}
function onScreen(canvas){const r=canvas.getBoundingClientRect();return !document.hidden&&r.width>0&&r.height>0&&r.bottom>0&&r.top<innerHeight&&r.right>0&&r.left<innerWidth}
async function firstRaster(ms){const c=$('globe'),end=performance.now()+3000;while(onScreen(c)&&performance.now()<end){if(+c.dataset.renderSerial>0&&+c.dataset.solarInstant===ms)return true;await startupDelay(16)}return false}
function afterPaint(){return new Promise(resolve=>{let done=false;const f=()=>{if(!done){done=true;clearTimeout(timer);resolve()}};const timer=setTimeout(f,120);requestAnimationFrame(()=>requestAnimationFrame(f))})}
async function exactCurrent(){for(;;){const v=timeline.view(modelNow(),performance.now()),ranges=[[v.ms,v.ms]],p=world.prepare(ranges);if(p){await p;continue}world.pin(ranges);return {v:{...v,utcMs:observationClock.asOfUtc(v.ms)},s:world.sample(v.ms)}}}
function showStartupCurrent({s,v},hasMap){
 paintCurrentNumbers(s,v);lastView={s,v};renderObservation(s,v);
 const rate=observationClock.rateAtModel(v.ms);put('world-clock-rate','Мир ×'+rate+' · 1 реальный день = '+rate+' сут. модели');
 const text='ДЕНЬ '+two(v.day+1)+' · '+timestamp(v.ms);for(const prefix of ['archive','dock']){const el=$(prefix+'-time'),range=$(prefix+'-range'),day=$(prefix+'-day');el.textContent=text;el.dateTime=new Date(observationClock.firstUtc(v.ms)).toISOString();el.dataset.modelMs=String(v.ms);range.max=String(Math.floor(v.total/1000));range.value=range.max;range.disabled=true;day.max=String(v.day+1);day.value=day.max;day.disabled=true;$(prefix+'-age').textContent='ДЕНЬ '+two(v.day+1)}
 $('mode-label').textContent='СНИМОК';$('world-moment').textContent='ДЕНЬ '+two(v.day+1)+' · ПРОВЕРЕНО';
 document.documentElement.dataset.startup='current';document.documentElement.dataset.currentReady='true';document.documentElement.dataset.currentModel=String(v.ms);document.documentElement.dataset.currentUtc=String(v.utcMs);$('q315-start-status').hidden=hasMap;$('q315-start-status').textContent=hasMap?'':'Карта недоступна. Проверенный снимок доступен.';
 $('globe-help').textContent=hasMap?'Проверенный снимок на '+timestamp(v.ms)+'. Загружается история…':'Карта недоступна. Загружается история…';
 document.querySelector('.paper').removeAttribute('aria-hidden');
}
async function main(){
 const [r,c]=await Promise.all([fetch('./data/world.json',{cache:'no-cache'}),fetch('./data/observation-clock.json',{cache:'no-cache'})]);if(!r.ok)throw Error('Не удалось получить историю мира');
 const worldBytes=new Uint8Array(await r.arrayBuffer()),spec=JSON.parse(new TextDecoder().decode(worldBytes));$('history-revision').hidden=!['resolved-genesis-v1','nacl-genesis-v1','co2-dry-reference-genesis-v1','coupled-water-genesis-v1'].includes(spec.historyRevision);if(spec.historyRevision==='coupled-water-genesis-v1')$('history-revision').textContent='Архив по модели IX: теплообмен с грунтом учитывает фазовые переходы воды во время самого нагрева и остывания. Вся история пересчитана от исходного снимка; эпоха, часы, атмосфера и исходные запасы сохранены. Это численное уточнение, а не новый приток воды.';else if(spec.historyRevision==='co2-dry-reference-genesis-v1')$('history-revision').textContent='Архив по модели VIII: уточнён отклик на CO₂ в диапазоне 6–100 мбар. Вне диапазона сохранён прежний наклон. Глобальное связывание O₂ больше не зависит от трёх точек наблюдения. Эпоха и исходные запасы сохранены.';else if(spec.historyRevision==='nacl-genesis-v1')$('history-revision').textContent='Архив с начала пересчитан по модели VII: уточнена температура плавления модельного раствора NaCl. Исходная эпоха и запасы сохранены.';if(!c.ok)throw Error('Не удалось получить общие часы планеты');const clockBytes=new Uint8Array(await c.arrayBuffer()),clockPolicy=JSON.parse(new TextDecoder().decode(clockBytes));
 world=await createCheckpointWorld({spec,worldBytes,clockPolicy,clockBytes});observationClock=createObservationClock(world.epoch,clockPolicy);waterBasis=waterBases(spec);waterReplay=createWaterReplay(world,spec);timeline=createTimeline(world.epoch);$('epoch').textContent=timestamp(world.epoch);$('epoch').dateTime=new Date(world.epoch).toISOString();
 let hasMap=false,first=await exactCurrent();
 try{
   if(window.q315Map)await deadline(window.q315Map.ready,8000);
   first=await exactCurrent();lastView=first;
   globe=await makeGlobe({canvas:$('globe'),marker:$('marker'),coord:$('coord'),name:$('marker-name'),initialSites:first.s.sites,initialClimate:{temp:first.s.temp,pressure:first.s.pressure},initialImage:window.q315Map?.image,drawRegionalPatches:!first.s.hydrology,epoch:world.epoch,instant:first.v.ms,
    onRotation:on=>{$('rotate').setAttribute('aria-pressed',String(on));$('rotate-icon').textContent=on?'Ⅱ':'▷';$('rotate-text').textContent=on?'Пауза':'Вращать';$('rotate').title=on?'Остановить вращение':'Продолжить вращение';},
    onZoom:updateZoomDisplay,
    onDetail:(state,meta={})=>{detailState=state;detailMeta=meta||{};detailLabel();},onViewScale:meta=>{if(Number.isFinite(meta?.maxZoom))currentZoomCap=meta.maxZoom;centralScale=meta?.kmPerCssPixel;updateZoomDisplay(meta?.zoom??currentZoom);},onPoints:placeModelPoints,onImpact:placeImpact,onSun:updateSun,onProbe:renderProbe,
    onHeight:state=>{heightMapState=state;$('height-status').textContent=state==='ready'?'MOLA · СЕТКА 0,5°':state==='error'?'MOLA · ДАННЫЕ НЕДОСТУПНЫ':'MOLA · ЗАГРУЗКА';detailLabel();renderTerrain();}});
   first=await exactCurrent();lastView=first;globe.update(first.s.sites,{drawRegionalPatches:!first.s.hydrology});globe.setClimate(first.s.temp,first.s.pressure);globe.setInstant(first.v.ms);
   let painted=await firstRaster(first.v.ms);
   if(first.v.ms>modelNow()){first=await exactCurrent();lastView=first;globe.update(first.s.sites,{drawRegionalPatches:!first.s.hydrology});globe.setClimate(first.s.temp,first.s.pressure);globe.setInstant(first.v.ms);painted=await firstRaster(first.v.ms)}
   if(first.v.ms>Math.max(world.epoch,modelNow()))throw Error('Часы изменились');
   hasMap=painted||!onScreen($('globe'));document.documentElement.dataset.firstRaster=painted?'true':'offscreen';
   if(!hasMap)throw Error('Карта не отрисована');
 }catch(e){if(window.q315Map?.image&&!globe)window.q315Map.image.src='';first=await exactCurrent();hasMap=false;document.documentElement.dataset.firstRaster='error';}
 showStartupCurrent(first,hasMap);await afterPaint();document.documentElement.dataset.archivePhase='loading';
 const guard=setInterval(()=>{if(lastView?.v.ms>Math.max(world.epoch,modelNow())){document.documentElement.dataset.startup='waiting';document.documentElement.dataset.currentReady='false';$('q315-start-status').hidden=false;$('q315-start-status').textContent='Часы изменились. Проверяем доступный снимок…';document.querySelector('.paper').setAttribute('aria-hidden','true')}},100);
 try{
 // Prime the actual first view (including the rolling 24-hour and surface
 // windows) before exposing timeline handlers. Normally one or two shards.
 const warm=world.prepare(viewRanges(timeline.view(modelNow(),performance.now())));if(warm)await warm;
 // The wall clock may cross a stride while a fetch is in progress. Initial
 // rendering cannot be null; recapture and prepare until it is ready.
 let initial=timeline.view(modelNow(),performance.now());for(let retry=world.prepare(viewRanges(initial));retry;retry=world.prepare(viewRanges(initial))){await retry;initial=timeline.view(modelNow(),performance.now());}
 installTimeline();installHydrology();cycleUI=installCyclePanel(SITES);installPolarLab();intervalUI=installInterval(world,observationClock);let s=showState(initial);while(!s){if(preparingView)await preparingView;s=showState();}comparison=installComparison({world,waterReplay,getSelected:()=>lastView?.v.ms??world.epoch,seek:seekSnapshot,now:modelNow,toUtc:observationClock.firstUtc,asOfUtc:observationClock.asOfUtc});let wasPlaying=false;
 window.setInterval(()=>{if(document.hidden)return;const perf=performance.now(),v=timeline.view(modelNow(),perf);
  if(v.playing||wasPlaying||perf-lastRefresh>=1000)showState(v);wasPlaying=v.playing;
 },100);
 document.addEventListener('visibilitychange',()=>{if(document.hidden)timeline.pause(modelNow(),performance.now());else showState();});
   clearInterval(guard);document.querySelector('.paper').inert=false;document.querySelector('.paper').removeAttribute('aria-hidden');delete document.documentElement.dataset.startup;document.documentElement.dataset.archivePhase='ready';document.documentElement.dataset.currentReady='true';$('q315-start-status').hidden=true;if(hasMap)$('globe-help').textContent=defaultHelp;
 }catch(e){clearInterval(guard);document.documentElement.dataset.archivePhase='error';document.documentElement.dataset.ready='limited';for(const box of ['timeline','archive-dock'])for(const el of $(box).querySelectorAll('input,button,select'))el.disabled=true;
   if(first.v.ms<=Math.max(world.epoch,modelNow())){if(globe&&hasMap){globe.update(first.s.sites,{drawRegionalPatches:!first.s.hydrology});globe.setClimate(first.s.temp,first.s.pressure);globe.setInstant(first.v.ms);await firstRaster(first.v.ms)}showStartupCurrent(first,hasMap);document.documentElement.dataset.startup='limited';$('globe-help').textContent='Предыдущая история недоступна. Показан последний проверенный текущий снимок. Обновите страницу.';}
   else{document.documentElement.dataset.startup='waiting';document.documentElement.dataset.currentReady='false';$('q315-start-status').hidden=false;$('q315-start-status').textContent='Проверенный снимок недоступен. Обновите страницу.';}return;
 }
 try{if(!globe||!hasMap)throw Error('map unavailable');
   const clear=()=>{activeSite=-1;clearPole();setImpactSelection(null);$('globe-help').textContent=defaultHelp;};
   $('globe').addEventListener('atlas-drag',clear);
   installObservation();installImpact();requestTransect();$('probe-clear').onclick=()=>globe.clearProbe();
   $('minus').onclick=()=>globe.zoom(-1);$('plus').onclick=()=>globe.zoom(1);$('rotate').disabled=false;$('rotate').onclick=()=>globe.spin();
   $('reset').disabled=false;$('reset').onclick=()=>{clear();globe.reset();};exitGlobeFullscreen=installFullscreen();document.documentElement.dataset.ready='true';
 }catch(e){fallback('Глобус не удалось отрисовать. Телеметрия и журнал доступны.');document.documentElement.dataset.ready='limited';}
}
function fallback(msg){const p=$('globe-help');p.classList.add('error');p.replaceChildren(document.createTextNode(msg+' '));const a=document.createElement('a');a.href='./assets/mars-viking.jpg';a.textContent='Открыть карту Viking';p.append(a);}
main().catch(()=>{fallback('Не удалось загрузить модель. Обновите страницу.');$('mode-label').textContent='НЕТ ДАННЫХ';$('q315-start-status').hidden=false;$('q315-start-status').textContent='Текущий снимок недоступен. Обновите страницу.';document.documentElement.dataset.archivePhase='error';});

