/** Preserve the Q314/Q293 stylesheet exactly but inline it in generated HTML
 * so the raster reference and actual globe occupy the same geometry from
 * first paint. The external CSS remains available for immutable releases. */
import fs from 'node:fs';import assert from 'node:assert/strict';import {createHash} from 'node:crypto';import {gzipSync} from 'node:zlib';
const [source,cssfile,out]=process.argv.slice(2),sha=b=>createHash('sha256').update(b).digest('hex'),raw=fs.readFileSync(source),css=fs.readFileSync(cssfile,'utf8');let h=raw.toString('utf8');
assert.equal(sha(css),'3df578deb9ad6a6e84baa09515d2a1df8a866a3aa98933bbd29dd48741eaecb1');assert(!/<\/style/i.test(css));
const sub=(a,b)=>{assert.equal(h.split(a).length,2,'patch anchor '+String(a).slice(0,100));h=h.replace(a,b)};
const link=h.match(/<link rel="stylesheet" media="print"[^>]+><noscript><link rel="stylesheet" href="\.\/style\.css"><\/noscript>/g);assert.equal(link?.length,1);sub(link[0],'<style id="q319-full-style">'+css+'</style><script>document.documentElement.dataset.styleReady="true"</script>');
const img=h.match(/<img id="q318-reference"[^>]+>/g);assert.equal(img?.length,1);sub(img[0],'');sub('<div class="scope" id="scope">','<div class="scope" id="scope">'+img[0]);
sub('</head>',`<style id="q318-stable-slot">
html:not([data-q318-preview=handed-off]) #planet[hidden]{display:block!important}
html:not([data-q318-preview=handed-off]) #planet :is(.paper,.chapter,.controls,.timeline,.layer-slot,.help,.ticker,.down,#q281-map-status){visibility:hidden!important;pointer-events:none}
html:not([data-q318-preview=handed-off]) #scope canvas{opacity:0!important;pointer-events:none}
#loading-shell:not([hidden]){position:fixed;bottom:0;left:0;right:0;z-index:10;margin:0;padding:8px 14px;max-width:none;min-height:0;background:#171815ef;border-top:1px solid #625d4c;font-size:12px;line-height:1.35}
#loading-shell p,#loading-shell strong{margin:0;padding:2px 0}
#loading-shell>h1,#loading-shell>p:not(#shell-loading){display:none}
#static-status:not([data-q319-alert]){position:absolute!important;width:1px;height:1px;padding:0!important;margin:-1px!important;overflow:hidden;clip-path:inset(50%);white-space:nowrap}
#static-status[data-q319-alert]{position:fixed!important;top:0;left:0;right:0;z-index:11;margin:0;font:14px/1.35 Arial,sans-serif;background:#482f23!important}
</style><script>addEventListener('DOMContentLoaded',()=>{const el=document.getElementById('static-status');if(!el)return;const show=()=>{el.toggleAttribute('data-q319-alert',/недоступн|последняя доступная|более раннее|не удалось|ошибк/i.test(el.textContent))};new MutationObserver(show).observe(el,{childList:true,subtree:true,characterData:true});show()},{once:true})</script></head>`);
sub('Исследовательская серия IX · загружается текущий снимок.','Загружается текущий снимок.');
fs.writeFileSync(out,h,{flag:'wx'});console.log(JSON.stringify({status:'PASS',sourceSHA:sha(raw),outputSHA:sha(h),exactStyleSHA:sha(css),bytes:Buffer.byteLength(h),gzipBytes:gzipSync(h).length,addedGzipBytes:gzipSync(h).length-gzipSync(raw).length}));
