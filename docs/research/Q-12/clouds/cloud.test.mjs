import test from 'node:test';import assert from 'node:assert/strict';
import {species,R,parcel,phaseEnergy,pPartial,internalEnergy,psatIce,settleTime,sediment,waterOptics,cloudMassForTau,tauForMass,compare,slab} from './cloud.mjs';
const testParcel=(T,p=150,h=.002)=>parcel({T,H:5000,otherKg:.5,vapor:{co2:p*5000*species.co2.M/R/T,h2o:h}});
test('No stock -> no cloud and warm unsaturated stock remains vapor',()=>{
 const empty=parcel({T:180,otherKg:1});assert.equal(phaseEnergy(empty,-1000).state.cloud.h2o,0);assert.equal(phaseEnergy(empty,-1000).state.cloud.co2,0);
 const warm=testParcel(205,100);assert.equal(phaseEnergy(warm,0).state.cloud.h2o,0);
});
test('Phase solve conserves each stock and energy, releases latent exactly once',()=>{
 for(const s of [testParcel(180,100),testParcel(140,200)]){
  const r=phaseEnergy(s,0);assert.ok(r.state.T>s.T);assert.ok(r.latentInternalJ>0);assert.ok(Math.abs(r.energyResidual)<1e-5);
  for(const k of ['co2','h2o']){assert.ok(Math.abs(r.state.vapor[k]+r.state.cloud[k]-s.vapor[k]-s.cloud[k])<1e-12);
   if(r.state.cloud[k]>0)assert.ok(Math.abs(pPartial(r.state,k)/psatIce(k,r.state.T)-1)<1e-10);
  }
  const re=phaseEnergy(r.state,36000);assert.ok(re.latentInternalJ<0||re.state.cloud.h2o===0);
 }
});
test('Condensation requires nuclei assumption; absence does not secretly create mass',()=>{
 const s=testParcel(180,100),r=phaseEnergy(s,0,{nuclei:{h2o:false,co2:false}});
 assert.ok(Math.abs(r.state.T-s.T)<1e-10);assert.equal(r.state.cloud.h2o,0);assert.equal(r.state.cloud.co2,0);
 assert.throws(()=>phaseEnergy(s,1e15),/outside/);
});
test('Settled condensate carries mass and thermal energy to lower interface, never evaporates from nothing',()=>{
 const u=phaseEnergy(testParcel(140,200),0).state,times={h2o:100000,co2:10000};
 const r=sediment(u,3600,times);assert.ok(r.fall.co2>r.fall.h2o);assert.ok(Math.abs(r.energyResidual)<1e-5);
 for(const k of ['h2o','co2'])assert.ok(Math.abs(r.state.cloud[k]+r.fall[k]-u.cloud[k])<1e-12);
 assert.ok(settleTime('co2',46e-6,5000,140,200).timeSec<settleTime('h2o',4e-6,5000,180,100).timeSec);
});
test('Optical thickness is derived from actual ice, units kg/m²; clear state exactly unchanged',()=>{
 for(const k of ['h2o','co2'])for(const tau of [0,.19,1]){
 const r=k==='h2o'?4e-6:46e-6,q=k==='h2o'?2.5:2.55;assert.ok(Math.abs(tauForMass(k,r,cloudMassForTau(k,r,tau,q),q)-tau)<1e-12);}
 const opt=waterOptics(0),b=compare({Ts:200,Tc:170,SW:300,sw:opt.sw,lw:opt.lw});
 assert.equal(b.deltaTOA,0);assert.equal(b.deltaGround,0);assert.equal(b.deltaCloud,0);
});
test('SW reflection and LW absorption/scattering have one energy ledger, no extra phase heat',()=>{
 for(const tau of [.04,.19,.34,1])for(const ssa of [0,.8,1])for(const g of [0,.8,1]){
  const o={tau,ssa,g},p=slab(o);assert.ok(Math.abs(p.r+p.a+p.t-1)<1e-14);
  for(const SW of [0,400]){const q=compare({Ts:200,Tc:180,SW,downLW:10,sw:o,lw:o});assert.ok(Math.abs(q.active.closure)<1e-10&&Math.abs(q.clear.closure)<1e-10);assert.ok(Math.abs(q.deltaGround+q.deltaCloud-q.deltaTOA)<1e-10);}
 }
 const opt=waterOptics(cloudMassForTau('h2o',4e-6,.5,2.5)),night=compare({Ts:180,Tc:180,SW:0,downLW:0,sw:opt.sw,lw:opt.lw});assert.ok(night.deltaGround>0&&night.deltaCloud<0);
 // Perfect scattering cannot emit or absorb, but can change the ground radiation.
 const sc=compare({Ts:142,Tc:128,SW:0,downLW:0,sw:{tau:0,ssa:1},lw:{tau:.19,ssa:1,g:0}});
 assert.equal(sc.deltaCloud,0);assert.ok(sc.deltaGround>0);
});
