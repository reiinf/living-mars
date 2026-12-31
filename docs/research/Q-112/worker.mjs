import {unpack,Solver,compare} from './model.mjs';
import {raster} from './preview.mjs';
const expected={valles:'6c9fd0042d67b1906bd414dc3d6a14e2417d08fe9c78c73e710eb780d29545f9',hellas:'4814e582488095f4b745c1e185a796200ec54ee91d391b4e2771d70f8c20a039'};
const sha=async b=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',b)),x=>x.toString(16).padStart(2,'0')).join('');
self.onmessage=async({data})=>{
 try{
  if(data.kind==='echo'){
   // Transfer-only experiment; no solver or production I/O.
   const {final,rgba,transfer}=data;
   if(!(final instanceof Float64Array)||!(rgba instanceof Uint8ClampedArray)||rgba.length!==final.length*4||typeof transfer!=='boolean')throw Error('echo format');
   self.postMessage({kind:'echo',final,rgba},transfer?[final.buffer,rgba.buffer]:[]);
   return;
  }
  if(data.kind!=='solve'||!Object.hasOwn(expected,data.site)||!(data.fixture instanceof ArrayBuffer))throw Error('unknown fixture or input');
  const {site,fixture}=data;
  const started=performance.now();
  const fixture_sha256=await sha(fixture);if(fixture_sha256!==expected[site])throw Error('Fixture hash mismatch');
  const x=unpack(fixture);const prepStart=performance.now();const s=new Solver(x);const prep_ms=performance.now()-prepStart;
  const r=s.run({onProgress:r=>self.postMessage({kind:'progress',site,row:r})});
  const cmp=compare(r,x.reference,x.initial,x.mask);
  const prStart=performance.now(),rgba=raster(r.final,x.area),preview_ms=performance.now()-prStart;
  const final=r.final,final_sha256=await sha(final.buffer),rgba_sha256=await sha(rgba.buffer);
  delete r.final;
  self.postMessage({kind:'done',site,result:{...r,...cmp,fixture_sha256,final_sha256,rgba_sha256,prep_ms,preview_ms,worker_end_to_end_ms:performance.now()-started},final,rgba},[final.buffer,rgba.buffer]);
  self.postMessage({kind:'ownership',final_sender_bytes:final.buffer.byteLength,rgba_sender_bytes:rgba.buffer.byteLength});
 }catch(e){self.postMessage({kind:'error',message:String(e)});}
}
