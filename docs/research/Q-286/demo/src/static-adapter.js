import {openPrefix} from './bundle-reader.mjs';
export {installInterval as staticRollupInterval} from './rollup-interval-view.js';
const $=id=>document.getElementById(id),date=x=>new Intl.DateTimeFormat('ru-RU',{dateStyle:'short',timeStyle:'short'}).format(x);
export async function openStatic(){
 const reader=await openPrefix();
 window.q266Resident=Object.freeze({stats:reader.stats,cursor:reader.cursor,exact:reader.exact,preload:reader.preload});
 window.q264Resident=window.q266Resident;return {...reader,manifest:reader.meta};
}
export function showStatus(s,target){if(!s.frame){if(s.status==='error')$('static-status').textContent='Новая запись недоступна; показан прежний проверенный кадр.';return}const f=s.frame;$('static-status').textContent='Готовая серия IX · кадр '+date(f.utcMs)+(document.documentElement.dataset.ready==='true'?'':' · '+f.s.temp.toLocaleString('ru-RU',{maximumFractionDigits:2})+' °C · '+f.s.pressure.toLocaleString('ru-RU',{maximumFractionDigits:3})+' мбар')+(s.status==='after-coverage'?' · показана последняя доступная запись':s.status==='before-coverage'?' · показан первый кадр':'')}
export function degrade(id,msg){const el=$(id);if(!el)return;const head=el.querySelector(':scope > summary');for(const n of [...el.children])if(n!==head)n.hidden=true;const p=document.createElement('p');p.textContent=msg;el.append(p);el.dataset.staticUnavailable='true'}
