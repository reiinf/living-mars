/** Root HTML with no redirect. Preserve exact nested runtime relative paths.
 * Internal fragment anchors stay at actual root despite base href. */
import fs from 'node:fs';import assert from 'node:assert/strict';import {createHash} from 'node:crypto';
const [source,out]=process.argv.slice(2),sha=b=>createHash('sha256').update(b).digest('hex'),raw=fs.readFileSync(source);let h=raw.toString('utf8');
assert(h.includes('q318-reference')&&h.includes('q317-bootstrap-data')&&h.includes('q308Initial'));
assert(!/<base\b|http-equiv="refresh"/i.test(h));const token='<meta charset="utf-8">';assert.equal(h.split(token).length,2);
// Keep href="#..." attributes unchanged so existing app behavior (e.g. impact
// detail listener) still binds. Only default navigation is intercepted.
const code=`<base href="./docs/research/Q-308/view/"><script>
/* Root route uses nested runtime resource base, but same-document anchors must
   remain at the actual root URL. Never intercept external or non-fragment links. */
document.addEventListener('click',e=>{const a=e.target.closest?.('a[href^="#"]');if(!a||e.defaultPrevented||e.button!==0||e.ctrlKey||e.metaKey||e.shiftKey||e.altKey)return;const hash=a.getAttribute('href');if(!/^#[A-Za-z0-9_-]+$/.test(hash))return;const el=document.getElementById(hash.slice(1));if(!el)return;e.preventDefault();history.pushState(null,'',location.pathname+location.search+hash);requestAnimationFrame(()=>el.scrollIntoView({block:'start'}));},true);
</script>`;
h=h.replace(token,token+code);assert(!/http-equiv="refresh"/i.test(h));fs.writeFileSync(out,h,{flag:'wx'});
console.log(JSON.stringify({status:'PASS',sourceSHA:sha(raw),rootSHA:sha(h),bytes:Buffer.byteLength(h),base:'./docs/research/Q-308/view/',noRedirect:true}));
