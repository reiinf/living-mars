// Exact archived Q39 tendency at local current dry pressure (not fixed global pressure).
import readline from 'node:readline';
import {model,geometry} from '../../Q-39/vertical/model.mjs';
let cfg;
for await(const line of readline.createInterface({input:process.stdin,crlfDelay:Infinity})){
 try{
 const x=JSON.parse(line);
 if(x.init){cfg=x.init;console.log(JSON.stringify({ok:true}));continue;}
 if(!cfg)throw Error('not initialized');
 const flux=x.cells.map(c=>{
 const engine=model({...cfg,p:c.dryPressure});
 const sun=geometry(x.t,c.lat,c.lon,x.ls,engine.c.solar);
 const f=engine.tendency(c.T,sun.S,sun.mu);
 return {v:f.v,inc:f.inc,reflected:f.reflected,olr:f.olr,residual:f.residual,domain:f.domain};
 });
 console.log(JSON.stringify({ok:true,flux}));
 }catch(e){console.log(JSON.stringify({ok:false,error:String(e)}));}
}
