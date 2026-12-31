import {run} from './optical.mjs';
let C,table;
export function dispatch(msg,send){
 try{
  if(msg.type==='init'){C=msg.constants;table=Object.fromEntries(Object.entries(msg.table).map(([k,b])=>[k,new Float64Array(b)]));send({id:msg.id,ok:true,tableBytes:Object.values(table).reduce((s,v)=>s+v.byteLength,0)});return}
  if(msg.type!=='run'||!table)throw Error('worker initialization');
  const t=performance.now();const cpu=globalThis.process?.threadCpuUsage?.();const memory=globalThis.process?.memoryUsage?.();const sampled=memory?{...memory}:null;
  const callback=msg.sampleMemory&&sampled?()=>{for(const [k,v] of Object.entries(process.memoryUsage()))sampled[k]=Math.max(sampled[k],v)}:null;
  const result=run(new Float64Array(msg.snapshot),msg.kind,msg.flags,table,C,msg.sample,msg.chunk,callback);
  const cputime=cpu?process.threadCpuUsage(cpu):null;if(callback)callback();
  send({id:msg.id,ok:true,ms:performance.now()-t,threadCPUms:cputime?(cputime.user+cputime.system)/1000:null,memoryBefore:memory,sampledPeak:msg.sampleMemory?sampled:null,out:result.out.buffer,diagnostics:result.diagnostics.buffer},[result.out.buffer,result.diagnostics.buffer]);
 }catch(e){send({id:msg.id,ok:false,error:String(e.message||e)})}
}
