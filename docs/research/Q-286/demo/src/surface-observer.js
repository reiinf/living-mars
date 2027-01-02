// A scale and an archive reader, not a phase-transfer model. Neither advances the planet.
import {DAY,SITES} from './static-constants.js';
import {HYDROLOGY_SITES} from './static-constants.js';
import {massLabel} from './ground-section.js';

const nonnegative=x=>Number.isFinite(x)&&x>=0;
const formatter=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:3});
const num=x=>formatter.format(x);
const areaText=x=>x>0&&x<.001?'< 0,001':num(x);
export const TRACE_KG=1e-6; // A navigation threshold (1 mg on this m²), NOT an epoch/event.
const ranges=new Set([7,30]);

export function readSurface(column,id){
  const model=HYDROLOGY_SITES[id],d=column?.diagnostics;
  if(!model||!d)return null;
  const {poreRetainedKgM2:pore,exposedLiquidKgM2:outside,coverage}=d;
  const liquid=column.liquid,limit=model.poreRetentionKgM2;
  if(![liquid,pore,outside,coverage].every(nonnegative)||coverage>1||
    Math.abs(pore+outside-liquid)>1e-9||Math.abs(pore-Math.min(liquid,limit))>1e-9||
    Math.abs(coverage-Math.min(model.maxWetFraction,outside/model.filmDepthKgM2))>1e-9)return null;
  return {liquid,pore,outside,limit,coverage,areaCm2:coverage*10000,state:outside>0?'open':liquid>0?'pore':'dry'};
}

// Draw the square of *equivalent area* in the centre of a 100 × 100 drawing. Fixed centre
// is a legend convention, not a known location. No min-pixel radius, not even below 1 mg.
export function patchGeometry(areaCm2,zoom=1){
  if(!nonnegative(areaCm2)||areaCm2>10000||![1,10].includes(zoom))return null;
  const fullSide=Math.sqrt(areaCm2)*zoom,side=Math.min(100,fullSide);
  return {fieldSideCm:100/zoom,side,offset:(100-side)/2,clipped:fullSide>100};
}

// Up to 33 frames per window. Cache only the small integer-day readings for all three sites;
// never a full world, a future endpoint or a flow for the not-yet-completed daily step.
const X0=38,X1=346,Y0=14,Y1=138;
const compact=(x,y)=>x.toFixed(3)+' '+y.toFixed(3);
function upperBound(value){
  const exponent=10**Math.floor(Math.log10(value));
  for(const n of [1,1.25,1.5,2,2.5,3,4,5,6,8,10])if(n*exponent>=value-1e-12)return n*exponent;
  return 10*exponent;
}
export function chartGeometry(win){
  const {start,end,rows,limit}=win;
  const top=upperBound(1.09*Math.max(limit,...rows.map(p=>p.reading?.liquid||0)));
  const x=m=>end>start?X0+(X1-X0)*(m-start)/(end-start):X0,y=v=>Y1-(Y1-Y0)*v/top;
  const segments=[],areas=[];let segment=[],band=[];
  const close=()=>{if(band.length>1){let path='M'+compact(band[0][0],y(limit));
    for(const [xx,yy] of band)path+=' L'+compact(xx,yy);
    areas.push(path+' L'+compact(band.at(-1)[0],y(limit))+' Z');}band=[];};
  for(let i=0;i<rows.length;i++){
    const p=rows[i],r=p.reading,prev=rows[i-1];
    if(!r){if(segment.length)segments.push(segment.join(' '));segment=[];close();continue;}
    const xx=x(p.ms),yy=y(r.liquid);
    segment.push((segment.length?'L':'M')+compact(xx,yy));
    if(prev?.reading){
      const a=prev.reading.liquid,b=r.liquid;
      if((a<=limit&&b>limit)||(a>limit&&b<=limit)){
        const crossing=x(prev.ms)+(xx-x(prev.ms))*(limit-a)/(b-a);
        band.push([crossing,y(limit)]);if(b<=limit)close();
      }
    }
    if(r.liquid>limit)band.push([xx,yy]);
  }
  if(segment.length)segments.push(segment.join(' '));close();
  const last=rows.at(-1);
  return {top,thresholdY:y(limit),line:segments.join(' '),fill:areas.join(' '),
    endX:last?.reading?x(last.ms):null,endY:last?.reading?y(last.reading.liquid):null};
}

export function installSurfaceObserver({world,seek,history},doc=document){
  const root=doc.getElementById('surface-observer');if(!root)return null;
  const ids=new Map(),el=id=>{if(!ids.has(id))ids.set(id,doc.getElementById('surface-'+id));return ids.get(id);};
  const text=(id,val)=>{const a=el(id);if(a.textContent!==val)a.textContent=val;};
  const attr=(id,k,val)=>{const a=el(id);if(a.getAttribute(k)!==String(val))a.setAttribute(k,String(val));};
  let selected=null,span=30,zoom=1,traceMs=null;
  const band=el('band'),zoomButtons=root.querySelectorAll('[data-magnify]'),rangeButtons=root.querySelectorAll('[data-window]');
  const draw=()=>{
    if(!selected)return;
    const {frame,site,index,view}=selected,stored=history(view.ms,index,span),startMs=Math.max(world.epoch,view.ms-span*DAY),reading=readSurface(frame.hydrology?.sites?.[index],site.id);
    const win=stored??{start:startMs,end:view.ms,limit:HYDROLOGY_SITES[site.id].poreRetentionKgM2,rows:[...(startMs<view.ms?[{ms:startMs,reading:null}]:[]),{ms:view.ms,reading}]},r=win.rows.at(-1).reading,g=chartGeometry(win);
    root.dataset.rollupStatus=stored?'ready':'unavailable';text('rollup-note',stored?'График: точные серверные записи; линии между ними служат только для чтения графика.':'Нет проверенной истории для этого кадра. Показано только точное текущее значение; прошлое не реконструировано.');
    const start=win.rows[0].reading;
    root.dataset.phase=r?.state??'unknown';root.dataset.mode=view.mode;root.dataset.site=site.id;
    text('site',site.name);text('moment','День '+(view.day+1)+' · '+(view.mode==='live'?'сейчас':'архив'));
    text('area',r?areaText(r.areaCm2)+' см²':'—');text('share',r?areaText(r.coverage*100)+' % площадки':'Доля неизвестна');
    text('open-mass',r?massLabel(r.outside):'—');
    text('explain',!r?'В этом снимке массы фаз не разделены. Это не сухая поверхность.':
      r.state==='dry'?'Жидкой воды в этой колонке нет. Лёд и водяной пар не смачивают площадку на схеме.':
      r.state==='pore'?'Жидкая вода уже есть, но все '+massLabel(r.pore)+' удерживаются в порах. Сверху поверхность ещё сухая.':
      'Поры удерживают '+massLabel(r.pore)+'. Ещё '+massLabel(r.outside)+' жидкой H₂O находится вне пор; только её площадь закрашена.');
    const square=patchGeometry(r?.areaCm2??0,zoom);
    for(const key of ['x','y'])attr('patch',key,square.offset);
    for(const key of ['width','height'])attr('patch',key,square.side);
    text('field',square.fieldSideCm+' × '+square.fieldSideCm+' см');
    text('tick',square.fieldSideCm+' см');text('middle-tick',square.fieldSideCm/2);
    text('grid-note',zoom===1?'Одна клетка: 10 × 10 см.':square.clipped?'Одна клетка: 1 × 1 см. След шире поля лупы.':'Одна клетка: 1 × 1 см.');
    text('axis-top',num(g.top)+' кг');attr('line','d',g.line);attr('fill','d',g.fill);
    for(const k of ['y1','y2'])attr('limit-line',k,g.thresholdY.toFixed(3));
    attr('end','visibility',g.endX===null?'hidden':'visible');
    if(g.endX!==null){attr('end','cx',g.endX.toFixed(3));attr('end','cy',g.endY.toFixed(3));}
    text('limit',num(win.limit)+' кг');text('begin',start?massLabel(start.liquid):'—');text('current',r?massLabel(r.liquid):'—');
    text('span',num((win.end-win.start)/DAY)+' сут. модели');
    const stamp=ms=>{const sec=Math.floor((ms-world.epoch)/1000),d=Math.floor(sec/86400),h=Math.floor(sec%86400/3600),m=Math.floor(sec%3600/60);
      return 'День '+(d+1)+', '+String(h).padStart(2,'0')+':'+String(m).padStart(2,'0');};
    text('from',stamp(win.start));text('to',stamp(win.end));
    const a=stamp(win.start),b=stamp(win.end);text('graph-desc',a+' — '+b+'. Жидкая вода: с '+(start?massLabel(start.liquid):'неизвестного значения')+' до '+(r?massLabel(r.liquid):'неизвестного значения')+'. Предел пор '+massLabel(win.limit)+'.');
    traceMs=null;if(stored){for(let j=1;j<win.rows.length;j++){const a=win.rows[j-1],b=win.rows[j];if(a.reading&&b.reading&&a.reading.outside<TRACE_KG&&b.reading.outside>=TRACE_KG&&(b.ms===view.ms||(b.ms-world.epoch)%DAY===0)){traceMs=b.ms;break;}}}el('trace').disabled=traceMs===null;
    text('trace-note',!stored?'Нет проверенной истории.':start?.outside>=TRACE_KG?'След уже был в начале окна.':traceMs!==null?'Первый записанный кадр после перехода через 1 мг: '+stamp(traceMs)+'. Точный момент перехода не вычисляется.':'В показанных записях перехода через 1 мг не найден.');
    band.dataset.start=String(win.start);band.dataset.end=String(win.end);
  };
  zoomButtons.forEach(b=>b.onclick=()=>{zoom=Number(b.dataset.magnify);zoomButtons.forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();});
  rangeButtons.forEach(b=>b.onclick=()=>{span=Number(b.dataset.window);rangeButtons.forEach(x=>x.setAttribute('aria-pressed',String(x===b)));draw();});
  el('trace').onclick=()=>{if(traceMs!==null)seek(traceMs);};
  return {sync(frame,site,index,view){selected={frame,site,index,view};draw();}};
}
