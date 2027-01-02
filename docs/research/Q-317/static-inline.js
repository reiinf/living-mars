/* One-shot display of the immutable, verified, build-time projected row.
 * This is a timestamped last snapshot, never a claim about a later live instant. */
(()=>{'use strict';
 const d=document.documentElement, el=document.getElementById('q317-bootstrap-data');
 if(!el)return;
 const fail=()=>{d.dataset.q317Bootstrap='rejected';};
 const sha=async s=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(s))),x=>x.toString(16).padStart(2,'0')).join('');
 const hex=x=>typeof x==='string'&&/^[a-f0-9]{64}$/.test(x);
 const ready=()=>d.dataset.currentReady==='true'||(document.getElementById('loading-shell')?.hidden===true);
 const fmt=(n,digits)=>n.toLocaleString('ru-RU',{minimumFractionDigits:digits,maximumFractionDigits:digits}).replace('-','−');
 const text=(id,v)=>{const a=document.getElementById(id);if(a)a.textContent=v;};
 (async()=>{
 let b;try{const raw=el.textContent;if(raw.length>64000||!hex(el.dataset.sha256)||await sha(raw)!==el.dataset.sha256)throw Error('inline digest');b=JSON.parse(raw);if(b.schema!=='living-mars-static-bootstrap-v1'||b.scope!=='verified Q308 immutable release'||!hex(b.descriptorSha256)||!hex(b.identity)||!hex(b.projectedRowsSha256)||!hex(b.rowSha256)||!hex(b.sampleSha256)||!Number.isSafeInteger(b.utcMs)||!Number.isSafeInteger(b.modelMs)||b.utcMs>Date.now()||Date.parse(b.observedUtc)!==b.utcMs||Date.parse(b.generatedUtc)>Date.now()||b.utcMs>b.coverage.endUtcMs||await sha(JSON.stringify(b.s))!==b.sampleSha256||![b.s.temp,b.s.pressure,b.s.wet,b.s.living,b.s.oxygenPct].every(Number.isFinite))throw Error('snapshot');}catch{fail();return;}
 const apply=()=>{if(ready()){d.dataset.q317Bootstrap='handed-off';return false;}if(b.utcMs>Date.now()){fail();return false;}const shell=document.getElementById('loading-shell'),cur=document.getElementById('shell-current'),msg=document.getElementById('shell-loading');if(!shell||!cur||!msg)return false;
 const stamp=new Date(b.utcMs).toISOString().replace('T',' ').replace(/:\d\d\.\d+Z$/,' UTC');
 const label='Последний проверенный снимок · '+stamp;const metrics=fmt(b.s.temp,2)+' °C · '+fmt(b.s.pressure,3)+' мбар · Вода '+fmt(b.s.wet*100,2)+'% · Жизнь '+fmt(b.s.living*100,2)+'% · O₂ '+fmt(b.s.oxygenPct,4)+'%';
 const stampEl=document.createElement('span');stampEl.id='q317-last-stamp';stampEl.textContent=label;msg.replaceChildren(stampEl);cur.textContent=metrics;cur.dataset.q317Owned='true';d.dataset.q317SnapshotUtc=String(b.utcMs);d.dataset.q317SnapshotModel=String(b.modelMs);d.dataset.q317SampleSha=b.sampleSha256;d.dataset.q317RowSha=b.rowSha256;d.dataset.q317Bootstrap='verified';
 const watch=()=>{if(ready()){d.dataset.q317Bootstrap='handed-off';delete cur.dataset.q317Owned;clearInterval(timer);return;}if(b.utcMs>Date.now()){if(cur.dataset.q317Owned==='true'){cur.textContent='';msg.textContent='Нет доступной записи для текущего времени.';delete cur.dataset.q317Owned;}fail();clearInterval(timer);}};const timer=setInterval(watch,100);watch();return true;};
 if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',apply,{once:true});else apply();
 })();
})();
