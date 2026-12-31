import {openPrefix} from './bundle-reader.mjs';
export {installInterval as staticRollupInterval} from './rollup-interval-view.js';
const $=id=>document.getElementById(id),date=x=>new Date(x).toISOString();
export async function openStatic(){
 const reader=await openPrefix();await reader.select(0);
 window.q266Resident=Object.freeze({stats:reader.stats,cursor:reader.cursor,exact:reader.exact,preload:reader.preload});
 window.q264Resident=window.q266Resident;return {...reader,manifest:reader.meta};
}
export function showStatus(s,target){if(!s.frame){if(s.status==='error')$('static-status').textContent='Будущие записи недоступны; показан прежний проверенный кадр.';return}const f=s.frame;$('static-status').textContent='Готовая серия IX · кадр '+date(f.utcMs)+(s.status==='after-coverage'?' · покрытие закончилось, показан последний кадр':s.status==='before-coverage'?' · показан первый кадр':f.utcMs>Date.now()?' · предварительный кадр будущего':'')+' · '+s.frameTier}
export function degrade(id,msg){const el=$(id);if(!el)return;const head=el.querySelector(':scope > summary');for(const n of [...el.children])if(n!==head)n.hidden=true;const p=document.createElement('p');p.textContent=msg;el.append(p);el.dataset.staticUnavailable='true'}
