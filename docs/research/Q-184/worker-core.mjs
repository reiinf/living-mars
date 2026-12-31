import {loadDerived,select,resultVector,finish,limits} from './selector.mjs';
let d=null,pending=null;
export function dispatch(m,send){
 try{
  if(m.kind==='init'){
   if(d||pending)throw Error('already initialized');d=loadDerived(m.manifest,m.derived);send({id:m.id,ok:true,kind:'ready',limits});return
  }
  if(!d)throw Error('worker not initialized');
  if(m.kind==='select'){
   if(pending)throw Error('pending unresolved job');
   const start=performance.now(),s=select(new Float64Array(m.input),m.columns,m.method,m.mode,d),v=resultVector(s),index=s.fallback.slice();
   if(m.wantFinish&&!s.complete)pending={id:m.id,state:s};
   send({id:m.id,ok:true,kind:'selected',partial:!s.complete,missing:s.missing,ms:performance.now()-start,out:v.buffer,fallback:index.buffer,awaitingFinish:!!pending},[v.buffer,index.buffer]);return
  }
  if(m.kind==='finish'){
   if(!pending||pending.id!==m.id)throw Error('stale or absent pending job');
   const state=pending.state;const start=performance.now(),s=finish(state,new Int32Array(m.index),new Float64Array(m.moments));pending=null;
   send({id:m.id,ok:true,kind:'complete',partial:false,missing:0,ms:performance.now()-start,out:s.agg.buffer},[s.agg.buffer]);return
  }
  if(m.kind==='discard'){
   if(!pending||pending.id!==m.id)throw Error('stale or absent pending job');pending=null;send({id:m.id,ok:true,kind:'discarded'});return
  }
  throw Error('unknown message')
 }catch(e){send({id:m.id,ok:false,error:String(e.message||e)})}
}
