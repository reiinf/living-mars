import test from 'node:test';
import assert from 'node:assert/strict';
import {canonical,parameters,energy,water,init,thermal,advance,integrateDay,run,insolation,fractionForStep,K,SITES} from './diurnal.mjs';
const {frames}=canonical(60);
const close=(a,b,tol=1e-8)=>assert.ok(Math.abs(a-b)<=tol,JSON.stringify({a,b,tol}));
test('physical orbital flux and dark geometry, genesis declination and longitude',()=>{
 const center=insolation(0,12,-118);close(center.mu,1,1e-12);close(center.toa,center.normal,1e-10);
 assert.equal(insolation(0,-12,62).toa,0);
 const phases=Array.from({length:366},(_,i)=>insolation(i*K.year/365,0,0).normal);
 assert.ok(Math.max(...phases)>712&&Math.min(...phases)<491);
 close(fractionForStep(.22,900),1-Math.pow(.78,900/86400),1e-13);
 close(1-Math.pow(1-fractionForStep(.22,900),96),.22,1e-13);
});
test('partition never adds capacity or wet stock, exact inherited enthalpy',()=>{
 for(let i=0;i<3;i++){const f=frames[44].sites[i],b=parameters(SITES[i].id);for(const layout of ['whole','buried','shallow']){
 const p=parameters(SITES[i].id,{layout}),s=init(p,f);
 close(p.Cs+p.Cd,b.C);close(water(s),f.ice+f.vapor+f.liquid);
 close(energy(p,s),b.C*f.groundTempC+K.LF*f.liquid+K.LS*f.vapor,1e-7);
 if(layout==='shallow')assert.ok(p.Cs>b.Cs);}}});
test('one-step known-energy disable exactly follows all three canonical columns',()=>{
 for(let i=0;i<3;i++){const r=run({frames,index:i,end:60,substeps:1,options:{layout:'whole'}});
 const f=frames[60].sites[i];close(r.final.wet.liquid,f.liquid);close(r.final.wet.groundTempC,f.groundTempC);close(r.final.wet.ice,f.ice);close(r.final.wet.vapor,f.vapor);
 close(r.integratedClosureJ,0,1e-6);
 for(const d of r.daily){close(d.endLiquid,frames[d.day].sites[i].liquid);close(d.endIce,frames[d.day].sites[i].ice);close(d.endVapor,frames[d.day].sites[i].vapor);}}});
test('actual phase transfers conservative; common substrate enthalpy, equal/opposite conduction and strict seconds',()=>{
 const p=parameters('hellas',{layout:'shallow'}),s=init(p,frames[44].sites[1]),e0=energy(p,s);
 const f=frames[45].sites[1];
 const r=advance(p,s,{qbase:5,sw:200,swRef:100,radRef:100,pressure:f.p,pco2:f.pco2},900);
 const e=r.ledger,dl=e.latentDemandJ-e.latentReleaseJ;
 close(energy(p,r.state)-e0,e.netJ,1e-8);close(water(s),water(r.state));close(dl,e.latentJ,1e-8);
 close(e.baseInJ-e.baseOutJ+e.solarAbsorbedJ-e.solarMeanDebitedJ+e.dampingReferenceJ-e.thermalRadiationTermJ-e.sensibleTermJ,e.netJ,1e-8);
 assert.equal(e.baseInJ,4500); assert.throws(()=>advance(p,s,{qbase:5,sw:200,swRef:100,radRef:100,pressure:f.p,pco2:f.pco2},0));
});
test('solar and radiation anomaly balance for each Earth-day incl. sunrise/sunset',()=>{
 for(let i=0;i<3;i++){const geo=SITES[i],f=frames[44].sites[i],p=parameters(geo.id,{layout:'shallow'});const d=integrateDay(p,init(p,f),geo,44,f,frames[45].sites[i],96,true);
 close(d.metrics.energy.solarAbsorbedJ,d.metrics.energy.solarMeanDebitedJ,1e-7);close(d.modelAnomalyJ,0,1e-4);
 close(d.metrics.energy.netJ,f.q,1e-4);close(d.metrics.liquidDaylightSeconds+d.metrics.liquidDarkSeconds,d.metrics.liquidSeconds,1e-7);close(d.metrics.daylightSeconds+d.metrics.darkSeconds,K.day);
 assert.equal(d.steps.length,96);assert.ok(d.metrics.maxSkin>=d.metrics.minSkin);
 close(d.metrics.energy.latentDemandJ-d.metrics.energy.latentReleaseJ,d.metrics.energy.latentJ,1e-7);}});
test('determinism, different reporting windows do not change state',()=>{
 const a=run({frames,index:1,end:60,substeps:48,options:{layout:'buried'},windows:[[0,60]]});
 const b=run({frames,index:1,end:60,substeps:48,options:{layout:'buried'},windows:[[0,60],[44,46]],traceDays:[45]});
 assert.deepEqual(a.daily,b.daily);assert.deepEqual(a.final,b.final);
});
test('split step refinement and physically distinct depth hypotheses near first liquid',()=>{
 const runx=(substeps,layout)=>run({frames,index:1,end:46,substeps,options:{layout},windows:[[44,46]]}).periods[0].metrics;
 const n=runx(96,'shallow'),m=runx(192,'shallow'),b=runx(96,'buried');
 assert.ok(Math.abs(n.maxLiquid-m.maxLiquid)<.1);
 assert.ok(Math.abs(n.liquidSeconds-m.liquidSeconds)<7200);
 assert.ok(b.liquidSeconds>m.liquidSeconds);
 assert.ok(n.minLiquid<1e-6&&n.maxLiquid>.01);
});
test('no dry/heat creation under zero unforced one-layer control',()=>{
 const p=parameters('olympus',{layout:'whole',solarScale:0}),f=frames[0].sites[2],s0=init(p,f);
 const x=integrateDay(p,s0,SITES[2],0,{...f,q:0},f,1);
 close(energy(p,s0),energy(p,x.state),1e-6); close(water(s0),water(x.state));close(x.metrics.energy.netJ,0,1e-7);
});
