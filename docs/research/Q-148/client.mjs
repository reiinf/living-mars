// Portable lifecycle controller for unchanged Q142 Q136 worker optical source.
// Factory returns an event adapter: post(message, transfer), subscribe(message,
// error), terminate(). Neither Node nor DOM APIs leak into this state machine.
const TABLE_COUNTS={K:6*9*232,FT:501*35,TT:6,PP:9,idx:232,weight:232,OUT:6,OP:239*3};
const TABLE_BYTES=250120, MAX_ROWS=320, INPUT_STRIDE=16, OUTPUT_STRIDE=19;
const fail=msg=>new Error(msg);
export class OpticalClient {
 #table;#C;#factory;#port=null;#generation=0;#id=0;#pending=null;#state='idle';#timeout;#retired=Promise.resolve();
 #stats={accepted:0,refused:0,aborted:0,stale:0,fatal:0,posted:0,transferredBytes:0,returnedBytes:0,maxPending:0,starts:0};
 constructor(factory,table,constants,timeoutMs=5000){
  if(typeof factory!=='function'||!Number.isFinite(timeoutMs)||timeoutMs<=0)throw fail('invalid client controls');
  // Own immutable master copies rather than trust caller mutation; init transfers fresh copies.
  this.#table={};for(const [k,n] of Object.entries(TABLE_COUNTS)){let a=table[k];if(!(a instanceof Float64Array)||a.length!==n||!a.every(Number.isFinite))throw fail('invalid table '+k);this.#table[k]=a.slice()}
  if(Object.keys(table).length!==Object.keys(TABLE_COUNTS).length||Object.values(this.#table).reduce((s,a)=>s+a.byteLength,0)!==TABLE_BYTES)throw fail('invalid table payload');
  this.#C=Object.freeze({...constants});this.#factory=factory;this.#timeout=timeoutMs;
 }
 get state(){return this.#state}
 stats(){return {...this.#stats,state:this.#state,generation:this.#generation,pending:this.#pending?1:0}}
 #endPending(p,err,value){if(this.#pending!==p)return;this.#pending=null;clearTimeout(p.timer);if(err)p.reject(err);else p.resolve(value)}
 #cancel(reason,failed=false){
  const p=this.#pending,port=this.#port;this.#port=null;this.#generation++;this.#state=failed?'failed':'idle';
  if(p)this.#endPending(p,fail(reason));if(port){try{this.#retired=Promise.resolve(port.terminate())}catch(e){this.#retired=Promise.reject(e)}this.#retired.catch(()=>{})}
 }
 abort(reason='aborted'){if(this.#port||this.#pending||this.#state==='initializing'){this.#stats.aborted++;this.#cancel(reason)}}
 #fault(g,err){if(g!==this.#generation){this.#stats.stale++;return}this.#stats.fatal++;this.#cancel('worker failed: '+(err?.message||err),true)}
 #message(g,m){
  const p=this.#pending;
  if(g!==this.#generation||!p||m?.id!==p.id){this.#stats.stale++;return}
  if(!m.ok){
   this.#stats.refused++;
   if(p.kind==='init'){this.#fault(g,m.error);return}
   this.#state='ready';this.#endPending(p,fail(m.error||'invalid worker request'));return
  }
  if(p.kind==='init'){
   if(m.tableBytes!==TABLE_BYTES){this.#fault(g,'wrong table bytes');return}
   this.#state='ready';this.#endPending(p,null,m);return
  }
  if(!(m.out instanceof ArrayBuffer)||m.out.byteLength!==p.rows*OUTPUT_STRIDE*8||!(m.diagnostics instanceof ArrayBuffer)||m.diagnostics.byteLength!==0||!Number.isFinite(m.ms)||m.ms<0||!new Float64Array(m.out).every(Number.isFinite)){this.#fault(g,'wrong or nonfinite result');return}
  this.#state='ready';this.#stats.accepted++;this.#stats.returnedBytes+=m.out.byteLength;this.#endPending(p,null,{...m,generation:g});
 }
 #request(kind,payload,transfer,rows=0){
  // Identity and deadline are attached before dispatch, including synchronous adapter faults.
  const g=this.#generation,id=++this.#id;const bytes=transfer.reduce((s,b)=>s+b.byteLength,0);
  return new Promise((resolve,reject)=>{
   const p={id,kind,rows,resolve,reject,timer:setTimeout(()=>this.#fault(g,'timeout'),this.#timeout)};
   this.#pending=p;this.#stats.maxPending=Math.max(this.#stats.maxPending,1);
   try{this.#port.post({...payload,id},transfer);this.#stats.posted++;this.#stats.transferredBytes+=bytes;
    if(transfer.some(b=>b.byteLength!==0))throw fail('not detached after transfer');
   }catch(e){this.#fault(g,e)}
  })
 }
 async start(){
  if(this.#state!=='idle'&&this.#state!=='failed')throw fail('client already active');
  const g=++this.#generation;this.#state='initializing';this.#stats.starts++;
  // Serialize retirement before fresh allocation. A stalled retirement is
  // a fault, not permission to accumulate additional worker isolates.
  let timer;try{await Promise.race([this.#retired,new Promise((_,reject)=>{timer=setTimeout(()=>reject(fail('worker retirement timeout')),this.#timeout)})]);if(g!==this.#generation)throw fail('start aborted');this.#port=this.#factory();this.#port.subscribe(m=>this.#message(g,m),e=>this.#fault(g,e))}
  catch(e){if(g===this.#generation)this.#fault(g,e);throw e}finally{clearTimeout(timer)}
  if(g!==this.#generation)throw fail('worker failed while starting');
  const table=Object.fromEntries(Object.entries(this.#table).map(([k,a])=>[k,a.slice().buffer]));
  return this.#request('init',{type:'init',table,constants:this.#C},Object.values(table))
 }
 // A caller whose input is rejected locally keeps ownership. Accepted inputs
 // MUST be exact, dedicated Float64Array; subarray or shared buffer not detached.
 async submit(input,flags,chunk=64,{sampleMemory=false}={}){
  if(this.#state!=='ready'||this.#pending)throw fail('worker busy or not ready');
  if(!(input instanceof Float64Array)||!(input.buffer instanceof ArrayBuffer)||input.byteOffset!==0||input.byteLength!==input.buffer.byteLength||input.length%INPUT_STRIDE||!input.length||input.length>MAX_ROWS*INPUT_STRIDE)throw fail('invalid or unowned snapshot');
  if(!Array.isArray(flags)||flags.length!==3||!flags.every(v=>typeof v==='boolean')||!Number.isInteger(chunk)||chunk<1||chunk>64)throw fail('invalid optical controls');
  this.#state='busy';return this.#request('run',{type:'run',snapshot:input.buffer,kind:'q136',flags:[...flags],sample:[],chunk,sampleMemory},[input.buffer],input.length/INPUT_STRIDE)
 }
 close(){this.abort('closed')}
}
export const bounds={tableBytes:TABLE_BYTES,maxRows:MAX_ROWS,inputBytes:MAX_ROWS*INPUT_STRIDE*8,resultBytes:MAX_ROWS*OUTPUT_STRIDE*8,scratchBytes:21*239*8,maxPending:1};
export function browserFactory(url){return()=>{const w=new Worker(url,{type:'module'});return {post:(m,t)=>w.postMessage(m,t),subscribe:(message,error)=>{w.onmessage=e=>message(e.data);w.onerror=e=>error(e.message||'worker error');w.onmessageerror=()=>error('worker messageerror')},terminate:()=>w.terminate()}}}
