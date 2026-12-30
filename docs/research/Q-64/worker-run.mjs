import http from 'node:http';import {Worker} from 'node:worker_threads';import {readFile,writeFile} from 'node:fs/promises';import {join} from 'node:path';
let tamper=false;const dir=process.argv[2],output=process.argv[3],server=http.createServer(async(req,res)=>{
 if(req.method!=='GET'||!/^\/data\/(valles|hellas)\.bin$/.test(req.url)){res.writeHead(404);res.end();return;}
 try{const b=await readFile(join(dir,req.url.split('/').at(-1)));if(tamper)b[b.length-1]^=1;res.writeHead(200,{'Content-Type':'application/octet-stream'});res.end(b);}
 catch(e){res.writeHead(500);res.end(String(e));}
});
await new Promise(r=>server.listen(0,'127.0.0.1',r));const base='http://127.0.0.1:'+server.address().port+'/';
function make(){return new Worker(new URL('./worker-node-shim.mjs',import.meta.url),{workerData:{base}});}
try{
 const out={runtime:process.version,note:'Node worker_threads shim, not browser',sites:{}};
 // Cancellation test of real worker object while active, then fresh worker.
 const cancelled=make();cancelled.postMessage({site:'valles'});await cancelled.terminate();out.cancel_terminated=true;
 for(const site of ['valles','hellas']){
  const w=make();const started=performance.now();let last=started,ticks=0,maxGap=0,progress=0;
  const timer=setInterval(()=>{const t=performance.now();maxGap=Math.max(maxGap,t-last);last=t;ticks++;},50);
  let result;
  try{
   result=await new Promise((resolve,reject)=>{
    w.on('error',reject);w.on('message',m=>{if(m.kind==='progress')progress++;else if(m.kind==='done')resolve(m.result);else if(m.kind==='error')reject(Error(m.message));});w.postMessage({site});
   });
   result.worker_wall_s=(performance.now()-started)/1000;result.main_ticks=ticks;result.main_max_tick_gap_ms=maxGap;result.progress_messages=progress;
   out.sites[site]=result;console.log(site,result.seconds,result.unequal_cells,ticks,maxGap);
  }finally{clearInterval(timer);await w.terminate();}
 }
 // Malformed site rejected by real worker before fetch; hash tampering check via altered server response.
 const w=make();out.invalid_site_rejected=await new Promise((res,rej)=>{w.on('error',rej);w.on('message',m=>res(m.kind==='error'&&m.message.includes('Unknown fixture')));w.postMessage({site:'../x'});});await w.terminate();
 tamper=true;const bad=make();out.tampered_fixture_rejected=await new Promise((res,rej)=>{bad.on('error',rej);bad.on('message',m=>res(m.kind==='error'&&m.message.includes('Fixture hash mismatch')));bad.postMessage({site:'hellas'});});await bad.terminate();
 if(!out.invalid_site_rejected||!out.tampered_fixture_rejected)throw Error('worker guard failed');
 await writeFile(output,JSON.stringify(out,null,2)+'\n');
}finally{server.close();}
