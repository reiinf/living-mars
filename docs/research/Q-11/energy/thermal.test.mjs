import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';
import {DAY,S0,E,makeGrid,mean,transport,dryDiffusion,dryReference,thermalStep,dailySolar,greenhouseFactor,olr,orbit} from './thermal.mjs';
import {run} from './run.mjs';
const a=makeGrid(),K=dryReference(),close=(x,y,e)=>assert.ok(Math.abs(x-y)<=e,x+' != '+y);
test('daylight integrated over spherical equal-area weights: S/4 independent of season, bounded polar darkness',()=>{
 for(const Ls of [0,30,90,120,180,270,359]){const solar=dailySolar(a,Ls,600);close(mean(a,solar),150,3e-4);assert(solar.every(v=>v>=0&&v<=600));}
 const s=dailySolar(a,90,600);assert.equal(s[0],0);assert(s.at(-1)>200);
 const orbitMean=mean(a,a.map(()=>0));close(orbitMean,0,1e-14);
});
test('transport vanishes at both poles and uniform state; advects sensible heat without global injection',()=>{
 const uniform=transport(a,a.map(()=>213),6.36);
 assert(uniform.source.every(v=>v===0));const t=a.map((b,i)=>180+50*Math.cos(3*b.lat*Math.PI/180)),f=transport(a,t,198,{exponent:1});
 assert.equal(f.flux[0],0);assert.equal(f.flux.at(-1),0);close(mean(a,f.source),0,1e-10);
 assert(mean(a,f.source.map((s,i)=>s/t[i]))>=0,'transport entropy production cannot be negative');
 const max=t.indexOf(Math.max(...t));assert(f.source[max]<0);
});
test('conservative finite volume converges to Legendre P1 diffusion eigenvalue -2D',()=>{
 for(const x of [36,72,144]){const b=makeGrid(x),T=b.map(v=>200+40*(v.u+v.v)/2),f=transport(b,T,6.36);for(let i=0;i<b.length;i++)close(f.source[i],-2*K*(T[i]-200),3e-10);}
});
test('all pressure closures share baseline, differ as explicit sensitivities, no atmospheric transport in vacuum',()=>{
 close(K,.11491301876296227,1e-14);close(dryDiffusion(6.36,{exponent:.4}),dryDiffusion(6.36,{exponent:1}),1e-14);
 assert.equal(dryDiffusion(0),0);assert.equal(dryDiffusion(198,{Dref:0}),0);
 close(dryDiffusion(198,{exponent:.4}),.45462410967540806,1e-14);
 assert(dryDiffusion(198,{exponent:1})>7*dryDiffusion(198));assert.throws(()=>dryDiffusion(50,{exponent:.1}));
});
test('TOA dry opacity outside fit never passes as measured; flat and inherited tail are distinct hypotheses',()=>{
 close(greenhouseFactor(198),greenhouseFactor(100),1e-12);assert(greenhouseFactor(198,{outside:'tail'})>greenhouseFactor(100));
 assert(olr(220,50)>olr(220,100));assert(olr(240,50)>olr(220,50));assert.throws(()=>olr(-2,20));
});
test('per-day integrated energy budget closes at high and low pressure with or without transport',()=>{
 for(const p of [6.36,20,100,198])for(const x of [0,K])for(const ex of [.4,1]){
 const T=a.map((v)=>210+20*Math.sin(v.lat*Math.PI/180)),s=thermalStep(a,T,p,p*.9,orbit(125),{Dspec:{Dref:x,exponent:ex}});
 assert(s.T.every(Number.isFinite));close(s.global.transportJm2,0,1e-7);close(s.global.residual,0,2e-7);assert.equal(s.global.sourceJm2,0);
 }
});
test('held-out measured TOA controls cannot be silently tuned to target annual surface alone',()=>{
 const r=JSON.parse(fs.readFileSync(new URL('./results.json',import.meta.url)));assert(r.modern.every(x=>!x.promotionGate));assert(r.modern[2].KRC_RMSE<r.modern[0].KRC_RMSE);
 assert(r.modern[2].holdoutRMSE>r.modern[0].holdoutRMSE);assert(r.modern[1].holdoutRMSE>20);assert(r.modern.every(x=>Math.abs(x.annualBias)<2.4));
 const p=r.pressures.filter(x=>x.p===198);assert(p[0].equatorMinusPole>p[1].equatorMinusPole&&p[1].equatorMinusPole>p[2].equatorMinusPole);
});
