import {parentPort} from 'node:worker_threads';import {Direct} from './direct.mjs';
const kernel=new Direct();
parentPort.on('message',m=>{try{
 const start=performance.now(),a=kernel.broadband(new Float64Array(m.input),m.fine,!!m.qa),out={id:m.id,ok:true,ms:performance.now()-start,moment:a.moment.buffer,scratchBytes:a.scratchBytes},transfer=[out.moment];
 if(a.spectra){out.spectra=a.spectra.buffer;transfer.push(out.spectra)}
 parentPort.postMessage(out,transfer)
 }catch(e){parentPort.postMessage({id:m.id,ok:false,error:String(e.message||e)})}});
