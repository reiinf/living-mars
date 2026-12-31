/** Browser-compatible worker. Actual spectral packet must come from authorized
 * compiled-RI/quad provider. Not publicly bundled or benchmarked in browser.
 * Caller must keep one row in flight and can terminate for cancellation.
 */
import {Direct} from './direct.mjs';
const kernel=new Direct();
self.onmessage=e=>{const m=e.data;try{
 const start=performance.now(),a=kernel.broadband(new Float64Array(m.input),m.fine,false);
 self.postMessage({id:m.id,ok:true,ms:performance.now()-start,moment:a.moment.buffer,scratchBytes:a.scratchBytes},[a.moment.buffer])
 }catch(e){self.postMessage({id:m.id,ok:false,error:String(e.message||e)})}};
