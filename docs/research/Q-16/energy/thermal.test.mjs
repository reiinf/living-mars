import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import zlib from 'node:zlib';
import {DAY,YEAR,periodicAdmittance,absC,phaseC,skin,q15Grid,soilCells,diffuseStep,remapFrost,periodicMoving,replayQ15Ground} from './thermal.mjs';
const near=(x,y,t)=>assert.ok(Number.isFinite(x)&&Math.abs(x-y)<=t,`${x} vs ${y}, tol ${t}`);
test('independent Phoenix active-transient material constants match analytic homogeneous skin physics',()=>{
 const m={k:.085,cv:1.05e6},sol=88775,w=2*Math.PI/sol,Y=periodicAdmittance(m,[0,w]);
 near(absC(Y),Math.sqrt(m.k*m.cv*w),1e-12);near(phaseC(Y),45,1e-12);
 near(skin(m.k,m.cv,sol),.05,.004); // same source derived skin; not independent annual polar measurement
});
test('semi-infinite step release compared to independent analytic energy integral',()=>{
 const m={k:.085,cv:1.05e6},cells=soilCells({...m,depth:.2,below:m},{refine:4,bottomDepth:6}),dt=1800,n=30*DAY/dt;
 let T=cells.map(()=>200),q=0,maxR=0;
 for(let j=0;j<n;j++){let v=diffuseStep(cells,T,160,dt);T=v.T;q+=v.q*dt;maxR=Math.max(maxR,Math.abs(v.residual));}
 const target=-2*Math.sqrt(m.k*m.cv)*40*Math.sqrt(n*dt/Math.PI);near(q/target,1,.005);assert(maxR<.001);
});
test('frost remap conserves sensible enthalpy and exported top mass',()=>{
 const x=remapFrost({m:4,T:[145,155]},5,147,1000,8),y=remapFrost({m:4,T:[145,155]},2,147,1000,8);
 near(x.exchange,-3000,1e-9);near(y.exchange,10000,1e-9);near(x.residual,0,1e-9);near(y.residual,0,1e-9);
 const z=remapFrost({m:3,T:[154,152]},0,147,1000,8);near(z.exchange,-9000,1e-9);assert.deepEqual(z.T,[]);
});
test('exact periodic finite seasonal slab closes without invented heat or initial deep energy',()=>{
 const n=96,T=Array.from({length:n},(_,i)=>150+30*Math.max(0,Math.sin(i*2*Math.PI/n))),m=Array.from({length:n},(_,i)=>100*Math.max(0,-Math.sin(i*2*Math.PI/n)));
 const s=soilCells({depth:.1,k:.04,cv:1e6,below:{k:.4,cv:1.55e6}},{bottomDepth:12});
 const x=periodicMoving(T,m,s,{rho:500,k:.18,cp:1000,nf:8,dt:YEAR/n});
 assert(x.maxPeriodK<1e-5);assert(x.maxResidual<.1);near(x.qNet+x.massSensible,x.dE,.1);near(x.dE,0,1);
});
test('frozen Q15 actual opening ground storage recovered with 10 layers and no phase reconstruction',()=>{
 const F=JSON.parse(zlib.gunzipSync(fs.readFileSync(new URL('forcing.json.gz',import.meta.url))));
 for(const b of F.bands){const grid=q15Grid(b.lat>0),T=b.rows.map(x=>x[0]),q=replayQ15Ground(grid.C,grid.K,b.initialGroundK,T);
 q.q.forEach((v,i)=>near(v,b.rows[i][2],1e-6));q.closing.forEach((v,i)=>near(v,b.finalGroundK[i],1e-6));}
});
test('source mapping support is explicit; Phoenix site retrieval is not direct excavation',()=>{
 const M=JSON.parse(fs.readFileSync(new URL('map.json',import.meta.url)));
 for(const b of M.bands){near(b.bins.reduce((s,x)=>s+x.areaFraction,0),b.supportFraction,1e-12);near(b.supportFraction+b.censoredFraction+b.unknownFraction,1,1e-10);}
 assert(M.bands.filter(x=>x.lo===-90||x.lo===-85||x.lo===80||x.lo===85).every(b=>b.supportFraction===0));assert(M.phoenix.nearestDepthM>.046);
});
test('causal controls, final steady thermal budget, convergence of decisive frost fringe',()=>{
 const R=JSON.parse(fs.readFileSync(new URL('results.json',import.meta.url))),S=R.regional.find(x=>x.group==='S50–90'),fr=R.regional.find(x=>x.group==='S50–60');
 assert(S.annualActualGroundWm2<0);assert(S.delta.periodicSpinOffset.growth>0);assert(S.delta.numericalMeshOnly.growth>0);
 assert(S.delta.denseFrostResistance.growth>0&&S.delta.porousFrostResistance.growth>0);
 assert(fr.coverage<.5&&Math.abs(fr.delta.jointMapPureWaterIce.growth)<.2&&fr.delta.porousFrostResistance.darkGrowth===0);
 for(const x of R.results){for(const k of ['dense','porous']){let z=x.frostLedger[k];assert(z.maxResidualJm2<.1&&z.periodicClosureK<1e-5);}
 if(x.refinement){assert(Math.sign(x.refinement.coarseGrowthKgM2)===Math.sign(x.refinement.fineGrowthKgM2));assert(Math.abs(x.refinement.deltaGrowthKgM2)<3);}}
});
