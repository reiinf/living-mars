// Persistent JSONL bridge to exact Q39 radiation; no duplicate radiative formula.
import readline from 'node:readline';
import {model,geometry} from '../../Q-39/vertical/model.mjs';
let engine=null, config=null;
const rl=readline.createInterface({input:process.stdin,crlfDelay:Infinity});
for await(const line of rl){
 try{
   const x=JSON.parse(line);
   if(x.init){config=x.init;engine=model(config);console.log(JSON.stringify({ok:true}));continue;}
   if(!engine)throw Error('uninitialized bridge');
   const {t,lat,lon,ls,T}=x;
   const sun=geometry(t,lat,lon,ls,engine.c.solar);
   const result=engine.tendency(T,sun.S,sun.mu);
   console.log(JSON.stringify({ok:true,flux:result,mu:sun.mu}));
 }catch(e){console.log(JSON.stringify({ok:false,error:String(e)}));}
}
