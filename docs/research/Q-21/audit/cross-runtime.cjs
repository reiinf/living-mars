const {readFileSync:read}=require('node:fs');const http=require('node:http');const {resolve,dirname}=require('node:path');
const {chromium}=require('playwright');const {pathToFileURL}=require('node:url');
async function main(){
 const root=resolve(process.argv[2]||'mars-live-q20');
 const {createWorld,DAY}=await import(pathToFileURL(resolve(root,'src/world.js')));
 const spec=JSON.parse(read(resolve(root,'data/world.json'))),node=createWorld(spec),epoch=node.epoch;
 const server=http.createServer((req,res)=>{if(req.url==='/'){res.writeHead(200,{'Content-Type':'text/html'}).end('<meta charset=utf-8>');return;}res.writeHead(200,{'Content-Type':'text/javascript'}).end(read(resolve(root,req.url.slice(1))));});
 await new Promise(r=>server.listen(0,'127.0.0.1',r));
 const b=await chromium.launch({executablePath:process.env.Q21_CHROMIUM||'/tmp/q21-chrome/chrome-headless-shell-linux64/chrome-headless-shell',args:['--no-sandbox']});
 try{
  const p=await b.newPage();await p.goto('http://127.0.0.1:'+server.address().port+'/');
  const times=[0,.375,1,128,1000,36525];
  const browser=await p.evaluate(async({spec,times})=>{const {createWorld,DAY}=await import('/src/world.js');const w=createWorld(spec);
   return times.map(d=>w.sample(w.epoch+d*DAY));},{spec,times});
  function differences(a,b,path='',acc=[]){if(Object.is(a,b))return acc;if(a&&b&&typeof a==='object'&&typeof b==='object'){
    const keys=new Set([...Object.keys(a),...Object.keys(b)]);for(const k of keys)differences(a[k],b[k],path+'.'+k,acc);
   }else acc.push({path,a,b,delta:typeof a==='number'&&typeof b==='number'?b-a:null});return acc;}
  for(const [i,t] of times.entries()){const n=node.sample(epoch+t*DAY),d=differences(n,browser[i]);console.log(JSON.stringify({day:t,diff:d.length,maxAbs:Math.max(...d.map(x=>Math.abs(x.delta??0)),0),examples:d.slice(0,5)},null,2));}
 }finally{await b.close();server.close();}
}
main().catch(e=>{console.error(e);process.exitCode=1;});
