/** Public Q308 display only. Preserve revision metadata and all renderer
 * controls/adaptation; remove the two unwanted explanatory UI captions. */
import assert from 'node:assert/strict';
const substitute=(s,a,b)=>{assert.equal(s.split(a).length,2,'Q324 patch anchor: '+a.slice(0,100));return s.replace(a,()=>b)};
export function removeTechnicalCaptions(html,app,globe){
 // The complete revision remains in the verified world input. Eliminate the
 // DOM leaf as well as dedicated writes to it (including the old prefill).
 const revision=html.match(/<p\b[^>]*\bid="history-revision"[^>]*>[^<]*<\/p>/g);
 assert.equal(revision?.length,1);html=substitute(html,revision[0],'');
 const writes=app.match(/\$\('history-revision'\)\.hidden=[^\n]*?;const clockPolicy=JSON\.parse\(meta\.clock\);/g);
 assert.equal(writes?.length,1);app=substitute(app,writes[0],'const clockPolicy=JSON.parse(meta.clock);');
 assert(!html.includes('id="history-revision"')&&!app.includes("$('history-revision')"));
 const badge=globe.match(/ const motionBadge=document\.createElement\('span'\);motionBadge\.textContent=[^\n]*\n motionBadge\.setAttribute\('role','status'\);[^\n]*canvas\.parentElement\.append\(motionBadge\);\n/g);
 assert.equal(badge?.length,1);globe=substitute(globe,badge[0],'');
 globe=substitute(globe,'if(!preview||zoom<=1.5){motionBadge.hidden=true;return;}','if(!preview||zoom<=1.5)return;');
 globe=substitute(globe,'  motionBadge.hidden=edge>=maxEdge;\n','');
 assert(!globe.includes('motionBadge'));
 return {html,app,globe};
}
