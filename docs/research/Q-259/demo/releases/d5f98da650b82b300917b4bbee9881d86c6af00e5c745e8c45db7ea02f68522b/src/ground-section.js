// A selected snapshot, never a step. Don't infer depth from mass or read next-step flows.
import {HYDROLOGY_SITES} from './static-constants.js';
import {INSIGHT_WAVE_REFERENCE as REF,harmonicGround} from './energy-bounds.js';

const finite=x=>Number.isFinite(x)&&x>=0;
const display=new Intl.NumberFormat('ru-RU',{maximumSignificantDigits:3});
export function massLabel(kg) {
  if(!finite(kg)) return '—';
  if(!kg) return '0 г';
  if(kg<1e-6) return '< 1 мг';
  if(kg<.001) return display.format(kg*1e6)+' мг';
  if(kg<1) return display.format(kg*1e3)+' г';
  return display.format(kg)+' кг';
}
export function groundSection(c,siteId) {
  const d=c?.diagnostics,limit=HYDROLOGY_SITES[siteId]?.poreRetentionKgM2;
  if(!c||!d||!finite(limit)) return null;
  const ice=c.ice,liq=c.liquid,vapor=c.vapor,inside=d.poreRetainedKgM2,outside=d.exposedLiquidKgM2,groundTempC=c.groundTempC;
  if(![ice,liq,vapor,inside,outside].every(finite)||!Number.isFinite(groundTempC)) return null;
  const tolerance=1e-9*Math.max(1,liq);
  if(Math.abs(liq-inside-outside)>tolerance||Math.abs(inside-Math.min(limit,liq))>tolerance) return null;
  const state=outside>0?'open':inside>0?'pore':ice>0?(vapor>0?'ice-vapor':'ice'):(vapor>0?'vapor':'empty');
  // A teaching example ONLY: thickness of a *completely saturated* uniform 1 m² slab at φ=.40.
  // 1 kg/m² liquid at ρ=1000 kg/m³ equals 1 mm water equivalent; actual stratigraphy is unknown.
  return {ice,liquid:liq,vapor,inside,outside,limit,total:ice+liq+vapor,groundTempC,
    leftToThreshold:Math.max(0,limit-inside),poreEquivalentMm:inside/.4,state};
}
export function amplitudeAtDepth(cm) {
  if(!Number.isFinite(cm)||cm<0||cm>30) throw new RangeError('depth cm: 0...30');
  const at=(p,a)=>harmonicGround({periodSeconds:p,diffusivityM2s:a,depthM:cm/100}).amplitudeRatio;
  return {diurnal:at(REF.solSeconds,REF.diurnalDiffusivityM2s),annual:at(REF.orbitalSeconds,REF.annualDiffusivityM2s)};
}
const verdict={ice:'Вся вода пока во льду.', 'ice-vapor':'Есть лёд и водяной пар; жидкой воды нет.',
  pore:'Вся жидкая вода удерживается порами; на поверхности её нет.',
  open:'Часть жидкой воды вышла за предел удержания пор.',vapor:'Вся вода в воздухе.',empty:'Запас воды пуст.'};
const pct=x=>x>0&&x<.001?'< 0,1 %':new Intl.NumberFormat('ru-RU',{maximumFractionDigits:1}).format(x*100)+' %';
const xPlot=r=>38+240*r,yPlot=cm=>24+102*cm/30;
export function installGroundSection(doc=document) {
  const get=id=>doc.getElementById(id),root=get('ground-slice');
  if(!root) return null;
  const text=(id,t)=>{const a=get(id);if(a.textContent!==t)a.textContent=t;};
  for(const name of ['diurnal','annual']){
    const coords=[];
    for(let i=0;i<=120;i++){const cm=i/4;coords.push((i?'L':'M')+xPlot(amplitudeAtDepth(cm)[name]).toFixed(2)+' '+yPlot(cm).toFixed(2));}
    get('depth-line-'+name).setAttribute('d',coords.join(' '));
  }
  const probe=get('depth-probe');
  function probeMoved(){
    const cm=Number(probe.value),r=amplitudeAtDepth(cm),y=yPlot(cm);
    text('depth-probe-output',cm+' см');probe.setAttribute('aria-valuetext',cm+' сантиметров');
    for(const n of ['diurnal','annual']) {
      const m=get('depth-marker-'+n);m.setAttribute('cx',String(xPlot(r[n])));m.setAttribute('cy',String(y));text('depth-pct-'+n,pct(r[n]));
    }
    get('depth-guide').setAttribute('y1',String(y));get('depth-guide').setAttribute('y2',String(y));
    text('depth-extrapolation',cm>10?'Ниже 10 см суточная кривая продолжает свойства верхнего грунта. Это допущение, не замер.':'На поверхности обе амплитуды приняты за 100 %. Это доли перепада температуры, не градусы.');
  }
  probe.addEventListener('input',probeMoved);probeMoved();
  return {sync(column,site,v) {
    const s=groundSection(column,site.id),diagram=get('ground-diagram'),meter=get('depth-pore-meter');
    text('depth-date','День '+(v.day+1)+' · '+(v.mode==='live'?'сейчас':'архив'));
    text('depth-site',site.name);text('depth-inventory',s?'Всего '+massLabel(s.total)+' H₂O на 1 м². Новая вода в эту колонку не поступает.':'Сколько здесь H₂O, снимок не сообщает.');text('depth-verdict',s?verdict[s.state]:'Фазы для этого снимка не разделены.');
    diagram.dataset.water=s?.state??'unknown';diagram.dataset.vapor=String(!!s?.vapor);
    for(const name of ['inside','outside','vapor','ice'])text('depth-'+name,s?massLabel(s[name]):'—');
    text('depth-temperature',s?new Intl.NumberFormat('ru-RU',{maximumFractionDigits:1}).format(s.groundTempC)+' °C':'—');
    text('depth-threshold',s?(s.leftToThreshold>0?'До порога '+massLabel(s.limit)+' не хватает '+massLabel(s.leftToThreshold)+' жидкой воды.':'Предел удержания достигнут: '+massLabel(s.limit)+' остаётся в порах.'):'Предел для снимка неизвестен.');
    if(s){meter.max=s.limit;meter.value=s.inside;meter.setAttribute('aria-valuetext',massLabel(s.inside)+' из '+massLabel(s.limit));}
    meter.hidden=!s;
    text('depth-geometry',s?(s.inside>0?'Для масштаба: если бы вся поровая вода заполнила сплошной пласт с 40 % пустот, его толщина была бы около '+display.format(s.poreEquivalentMm)+' мм при плотности 1 000 кг/м³, без учёта соли. Это пример пересчёта, а не место залегания.':'Поровой жидкости в выбранный момент нет. На какой глубине лежит лёд, из его массы определить нельзя.'):'Для этого снимка оценка недоступна.');
  }};
}
