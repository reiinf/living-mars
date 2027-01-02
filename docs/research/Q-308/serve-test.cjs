/** Shared local HTTP fixture with immutable content-addressed pool cache.
 * Never intercept browser requests (Playwright routing disables HTTP cache). */
const fs=require('fs'),path=require('path'),http=require('http'),zlib=require('zlib');
const MIME={'.html':'text/html','.js':'application/javascript','.mjs':'application/javascript','.css':'text/css','.bin':'application/octet-stream','.jpg':'image/jpeg','.webp':'image/webp','.svg':'image/svg+xml','.json':'application/json'};
exports.serve=async function(root){let active=null,corrupt=null,hold=null,held=[],requests=[],errors=[],gzip=new Map;
 const server=http.createServer((r,s)=>{let n=decodeURIComponent(new URL(r.url,'http://127.0.0.1').pathname);if(n.endsWith('/favicon.ico'))return s.writeHead(204).end();if(!n.startsWith('/living-mars/')||n.includes('..'))return s.writeHead(404).end();n=n.slice('/living-mars/'.length);if(n.endsWith('/'))n+='index.html';const f=path.join(root,n);requests.push({path:n,time:Date.now(),conditional:!!r.headers['if-none-match']||!!r.headers['if-modified-since']});
 if(n==='docs/research/Q-295/active.json'&&active!==null){const p=active,reply=()=>{if(s.destroyed)return;if(p===503||p===404){errors.push([p,n]);return s.writeHead(p,{'Cache-Control':'no-store'}).end()}return s.writeHead(200,{'Content-Type':'application/json','Cache-Control':'no-store'}).end(JSON.stringify(p))};if(hold&&n.endsWith(hold)){held.push(reply);return}return reply()}
 if(!fs.existsSync(f)||!fs.statSync(f).isFile()){errors.push([404,n]);return s.writeHead(404).end()}
 const bad=corrupt&&n.endsWith(corrupt),pool=n.includes('/Q-295/pool/'),key=f+(bad?'!bad':'');let b=gzip.get(key);if(!b){let raw=fs.readFileSync(f);if(bad){raw=Buffer.from(raw);raw[raw.length>>1]^=1}b=zlib.gzipSync(raw);gzip.set(key,b)}
 const send=()=>{if(s.destroyed)return;s.writeHead(200,{'Content-Type':MIME[path.extname(f)]||'application/octet-stream','Cache-Control':'no-store' /* deliberate: prove explicit CacheStorage, not implied HTTP freshness */,'Content-Encoding':'gzip','Content-Length':b.length});s.end(b)};
 if(hold&&n.endsWith(hold)){held.push(send);return}send()});
 await new Promise(r=>server.listen(0,'127.0.0.1',r));return {url:'http://127.0.0.1:'+server.address().port+'/living-mars/docs/research/Q-308/view/',requests,errors,setActive:p=>active=p,corrupt:file=>corrupt=file,hold:file=>hold=file,release(){hold=null;for(const x of held)x();held=[]},close(){for(const x of held)x();server.close()}};
}
