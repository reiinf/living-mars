// Presentation-only handoff. No world engine; A/B independently read exact verified records.
const $=id=>document.getElementById(id);
export function installQ211State({source,observationClock,comparison,globe,timeline,modelNow,regionalAtlasUI,last,state,apply}){
 let revision=0,after=null;
 const hit=()=>revision++;
 for(const e of ['pointerdown','keydown','input','change','scroll','wheel'])document.addEventListener(e,hit,{capture:true,passive:true});
 const details=()=>[...document.querySelectorAll('details')].map(e=>e.open);
 const pressed=selector=>document.querySelector(selector)?.getAttribute('aria-pressed')==='true';
 const btn=(name,value)=>document.querySelector('['+name+'="'+value+'"]');
 const choose=(id,value,event='change')=>{const el=$(id);if(!el)return;el.value=String(value);el.dispatchEvent(new Event(event,{bubbles:true}));};
 const clickIf=(attr,v)=>{if(v!==null&&btn(attr,v)?.getAttribute('aria-pressed')!=='true')btn(attr,v)?.click();};
 const current=()=>({
  ...state(),camera:globe.captureCamera(),compare:comparison.capture(),atlas:regionalAtlasUI.capture(),
  details:details(),interval:$('interval-site').value,depth:$('depth-probe').value,
  window:document.querySelector('[data-window][aria-pressed=true]')?.dataset.window??null,
  magnify:document.querySelector('[data-magnify][aria-pressed=true]')?.dataset.magnify??null,
  speed:$('archive-speed').value,scroll:[scrollX,scrollY],
  focus:document.activeElement?.id||null,revision
 });
 function modal(){return $('impact-dialog').open||!!document.fullscreenElement||$('planet-observer').classList.contains('is-expanded');}
 window.q211State={
  capture(){
   if(modal())throw Error('Закройте полноэкранный вид/карту кратера перед обновлением');
   const s=current();if(s.camera.busy||s.atlas.busy)throw Error('Завершите движение карты перед обновлением');
   return s;
  },
  unchanged(s){
   if(modal()||revision!==s.revision||scrollY!==s.scroll[1]||scrollX!==s.scroll[0])return false;
   const now=current();if(now.camera.busy||now.atlas.busy)return false;
   // Rotation is intentionally continuous, not a user interaction; other state must not change.
   const clean=x=>({...x,camera:{...x.camera,yaw:x.camera.spin?0:x.camera.yaw},focus:null,revision:0});
   return JSON.stringify(clean(now))===JSON.stringify(clean(s));
  },
  async restore(s){
   apply(s);
   await comparison.restore(s.compare,ms=>source.exact(ms,observationClock.firstUtc(ms)));
   await regionalAtlasUI.restore(s.atlas);
   choose('interval-site',s.interval);choose('depth-probe',s.depth,'input');
   clickIf('data-window',s.window);clickIf('data-magnify',s.magnify);clickIf('data-impact-light',s.impactLight);
   timeline.setSpeed(Number(s.speed),modelNow(),performance.now());$('archive-speed').value=$('dock-speed').value=s.speed;
   const ds=[...document.querySelectorAll('details')];if(ds.length!==s.details.length)throw Error('Состав панелей изменился');
   ds.forEach((x,i)=>x.open=s.details[i]);
   globe.restoreCamera(s.camera);
   after=()=>{document.documentElement.style.overflowAnchor='none';scrollTo({left:s.scroll[0],top:s.scroll[1],behavior:'instant'});if(s.focus)$(s.focus)?.focus({preventScroll:true});requestAnimationFrame(()=>requestAnimationFrame(()=>{scrollTo({left:s.scroll[0],top:s.scroll[1],behavior:'instant'});document.documentElement.style.overflowAnchor='';}));};
   scrollTo({left:s.scroll[0],top:s.scroll[1],behavior:'instant'});
  },
  afterSwap(){after?.();after=null;}
 };
}
