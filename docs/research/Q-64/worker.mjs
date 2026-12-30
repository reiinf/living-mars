import {unpack,Solver,compare} from './model.mjs';
const expected={valles:'6c9fd0042d67b1906bd414dc3d6a14e2417d08fe9c78c73e710eb780d29545f9',hellas:'4814e582488095f4b745c1e185a796200ec54ee91d391b4e2771d70f8c20a039'};
const hex=b=>Array.from(new Uint8Array(b),x=>x.toString(16).padStart(2,'0')).join('');
self.onmessage=async({data})=>{
 try{
  const site=data.site;if(!Object.hasOwn(expected,site))throw Error('Unknown fixture');
  const response=await fetch('./data/'+site+'.bin');if(!response.ok)throw Error('Fixture unavailable');
  const raw=await response.arrayBuffer();const sha=hex(await crypto.subtle.digest('SHA-256',raw));if(sha!==expected[site])throw Error('Fixture hash mismatch');
  const x=unpack(raw),s=new Solver(x);
  const r=s.run({onProgress:r=>self.postMessage({kind:'progress',site,row:r})});const cmp=compare(r,x.reference,x.initial,x.mask);
  const final_sha256=hex(await crypto.subtle.digest('SHA-256',r.final.buffer));delete r.final;
  self.postMessage({kind:'done',site,result:{...r,...cmp,fixture_sha256:sha,final_sha256}});
 }catch(e){self.postMessage({kind:'error',message:String(e)});}
}
