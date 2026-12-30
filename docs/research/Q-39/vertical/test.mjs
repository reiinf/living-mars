import assert from 'node:assert/strict';
import {model,SOL,geometry} from './model.mjs';
let maxResidual=0;
for(const cfg of [{lw:'grey',weights:[1]},{lw:'grey'},{},{sw:'q15',vis:.3},{deepCapacity:200000,deepConductance:.5}]){
 const m=model(cfg);let initial=m.C.map(()=>210);
 for(let i=0;i<80;i++){
   let T=initial.map((_,j)=>140+(i*19+j*37)%140),mu=i/80,S=650*mu;
   let r=m.tendency(T,S,mu);
   maxResidual=Math.max(maxResidual,Math.abs(r.residual));assert(Math.abs(r.residual)<1e-8);
   assert(Math.abs(S-r.swGround-r.reflected-r.swAir.reduce((s,x)=>s+x,0))<1e-8);
   assert(r.reflected>=-1e-10&&r.swGround>=-1e-10&&r.swAir.every(x=>x>=-1e-10));
   if(i===0)assert(r.swGround===0&&r.reflected===0&&r.swAir.every(x=>x===0));
 }
 let r=m.run(initial,0,SOL,18.44,180,22);
 assert(Math.abs(r.residual)<1e-5);assert(r.maxFluxResidual<1e-8);assert(r.TsMin>0);
}
const transparent=model({pcFraction:0,vis:0,sw:'q15',sensible:0,convection:false,solar:0});
let r=transparent.run([210,210,210],0,5000,90,0,270);
assert.deepEqual(r.T.slice(1),[210,210]);assert(r.T[0]<210);assert.equal(r.ledger.incident,0);assert(Math.abs(r.residual)<1e-6);
assert.equal(geometry(0,90,0,270).S,0);
const w=model({lw:'grey',weights:[1]}),old=w.tendency([210,210],400,.5);
assert(Math.abs(old.swGround-(1-.25)*.95*400)<1e-10);
assert(Math.abs(old.swAir[0]-.05*(400+.25*.95*400))<1e-10);
console.log(JSON.stringify({passed:true,instantaneousCases:400,maxResidualWm2:maxResidual}));
