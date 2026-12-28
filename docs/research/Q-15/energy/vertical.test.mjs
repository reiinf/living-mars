import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {verticalSW,prepareColumn,prepareDailyVerticalSW,angularGrid} from './vertical.mjs';
const close=(a,b,t)=>assert.ok(Number.isFinite(a)&&Math.abs(a-b)<=t,`${a} vs ${b}, tol=${t}`),sum=a=>a.reduce((s,x)=>s+x,0),vec=x=>[x.surfaceAbsorbed,...x.layerAbsorbed,x.reflected];
test('vacuum and direct/diffuse albedo separation, exact day averaging',()=>{
 const layers=[{tauVis:0},{tauVis:0}],mu=.4,r=verticalSW({S:1,mu,layers,albedoDirect:.25,albedoDiffuse:.75});
 vec(r).forEach((v,i)=>close(v,[.75,0,0,.25][i],1e-12));close(r.directAtGround,1,1e-12);close(r.diffuseAtGround,0,1e-12);
 const d=prepareDailyVerticalSW({layers,Snormal:10,prepared:[{mu:.2,weight:.25},{mu:.8,weight:.25}],normalizeTo:17})(m=>({albedoDirect:m/2,albedoDiffuse:.4}));
 close(d.incoming,17,1e-12);close(d.reflected,17*(.2*.1+.8*.4),1e-12);close(d.surfaceAbsorbed+d.reflected,17,1e-12);
 assert.throws(()=>verticalSW({S:1,mu:0,albedo:.2,layers}));
 assert.equal(verticalSW({S:0,mu:0,albedo:.2,layers}).incoming,0);
});
test('black pure absorption Beer-Lambert each layer exact, reverse direction for reflected ray',()=>{
 const mu=.32,layers=[{tauVis:.22,omega:0},{tauVis:.1,omega:0},{tauVis:.34,omega:0}];
 const a=verticalSW({S:1,mu,layers,albedoDirect:0,albedoDiffuse:.9});
 let B=1;for(let i=layers.length-1;i>=0;i--){const next=B*Math.exp(-layers[i].tauVis/mu);close(a.layerAbsorbed[i],B-next,1e-12);B=next;}
 close(a.surfaceAbsorbed,B,1e-12);close(a.reflected,0,1e-12);
 // Isotropic Lambert surface outgoing integral independently by fine midpoint in μ.
 const N=200000,I=t=>t===0?1:Array.from({length:N},(_,i)=>(i+.5)/N).reduce((s,x)=>s+2*x*Math.exp(-t/x)/N,0);
 const b=verticalSW({S:1,mu,layers,albedoDirect:.5,albedoDiffuse:.9,nStreams:16});let above=0;
 for(let i=0;i<layers.length;i++){let x=above+layers[i].tauVis;close(b.layerAbsorbed[i],a.layerAbsorbed[i]+.5*B*(I(above)-I(x)),.00008);above=x;}
 close(b.reflected,.5*B*I(above),.00008);close(b.surfaceAbsorbed,.5*B,1e-12);
});
test('multiple reflections in conservative atmosphere, no false radiant absorption',()=>{
 for(const mu of [.01,.1,.6,1]){const r=verticalSW({S:1,mu,albedo:1,layers:[{tauVis:1.5,omega:1,g:.65},{tauVis:1.5,omega:1,g:.8}]});
 close(r.surfaceAbsorbed,0,1e-10);close(r.reflected,1,1e-10);r.layerAbsorbed.forEach(x=>close(x,0,1e-10));}
});
test('identical slab split preserves effective radiation and layer-summed heat',()=>{
 const l={omega:.93,g:.65},input={S:1,mu:.34,albedo:.38};
 const a=verticalSW({...input,layers:[{...l,tauVis:.74}]}),b=verticalSW({...input,layers:[{...l,tauVis:.37},{...l,tauVis:.37}]});
 close(a.reflected,b.reflected,1e-10);close(a.surfaceAbsorbed,b.surfaceAbsorbed,1e-10);close(a.layerAbsorbed[0],sum(b.layerAbsorbed),1e-10);
});
test('packed daily replay exactly matches explicit directional calls and no cache quantization',()=>{
 const layers=[{tauVis:.23,omega:.9,g:.65},{tauVis:.17,omega:.98,g:.8}],prepared=[{mu:.03,weight:.03},{mu:.45,weight:.13},{mu:.999,weight:.12}];
 const albedo=m=>({albedoDirect:.45-.2*m,albedoDiffuse:.32}),Snormal=586.2;
 const d=prepareDailyVerticalSW({layers,prepared,Snormal})(albedo),manual=[0,0,0,0];
 for(const p of prepared){const a=verticalSW({layers,mu:p.mu,S:Snormal*p.mu,...albedo(p.mu)});vec(a).forEach((x,i)=>manual[i]+=p.weight*x);}
 vec(d).forEach((x,i)=>close(x,manual[i],1e-10));close(d.residual,0,1e-10);
});
test('unsupported strong anisotropy explicitly rejected; incident geometry retains grazing beam',()=>{
 assert.throws(()=>verticalSW({S:1,mu:.6,albedo:.3,layers:[{tauVis:.4,omega:.98,g:.89}]}));
 const r=verticalSW({S:1,mu:1e-7,albedo:.3,layers:[{tauVis:.5,omega:.93,g:.65}]});
 close(r.residual,0,1e-10);assert(r.reflected>0);assert(r.directAtGround===0);
});
test('independent frozen holdout and tightening seed/phase options stay within stated tolerances',()=>{
 const d=JSON.parse(fs.readFileSync(new URL('./results.json',import.meta.url)));
 assert.equal(d.regular.Q15.n,18);assert(d.regular.Q15.maxAbs<=.005);
 assert(d.regular.Q15.rmse<=.005);assert(d.edge.Q15.maxAbs<=.01);
 assert(d.regular.maxConvergence.combined<.005);assert(d.regular.maxConvergence.thin4x<.002);
 assert(d.regular.maxConvergence.phaseTable<.001);
 assert.equal(d.unsupported.length,2);
});
