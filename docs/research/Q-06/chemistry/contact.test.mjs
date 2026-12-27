import test from 'node:test';import assert from 'node:assert/strict';import {begin,elements,referenceRate,advance,fromView,condition} from './mineral-contact.mjs';
import {canonical,replay} from './replay.mjs';
const DAY=86400,norm=(x,y,e=1e-10)=>assert.ok(Math.abs(x-y)<=e,`${x} ≠ ${y}`);
const open=begin(),wet={liquidKg:.8,tempK:254.15,stable:true,waterActivity:.80,saltMassFraction:.233,meltPointC:-21.1,pressureMbar:90};
const warm={...wet,liquidKg:10,tempK:283.15,waterActivity:.991,saltMassFraction:.01};
const dry={...wet,liquidKg:0,waterActivity:null,saltMassFraction:null,stable:false};
test('reactant and unit conversion closure; no redox/energy claimed',()=>{
 const r=advance(open,wet,DAY);
 assert.ok(r.extentMol>0);norm(r.state.acidH,open.acidH-4*r.extentMol);
 norm(r.state.releasedFeII,2*r.extentMol);norm(r.state.releasedSilicic,r.extentMol);norm(r.state.fayalite,open.fayalite-r.extentMol);
 for(const [k,v]of Object.entries(elements(open)))norm(v,elements(r.state)[k]);
 assert.equal(r.energyInJ,null);assert.equal(r.energyOutJ,null);assert.equal(r.deltaGJmol,null);
 assert.equal(r.affectedCanonicalState,false);assert.equal(r.liquidMassChangeKg,0);assert.equal(r.dryGasMassChangeKg,0);
});
test('exact source-form rate benchmark and sensible salt/temperature/pH sensitivity',()=>{
 const h=10**-4,ref=1e4*(1.1e-10*h**.69+3.2e-14+1.2e-16*h**(-.31));
 norm(referenceRate(4),ref,1e-17);
 assert.ok(advance(open,warm,DAY).extentMol>advance(open,wet,DAY).extentMol*100);
 assert.ok(advance(open,wet,DAY,{activationKJMol:30}).extentMol>advance(open,wet,DAY).extentMol);
 norm(advance(open,wet,DAY,{brineFactorAt23Wt:1}).extentMol,10*advance(open,wet,DAY).extentMol,1e-14);
 assert.ok(referenceRate(2)>referenceRate(7));
});
test('no dry phase transfer, unknown stability bounded, no reactant/area/off equals zero',()=>{
 for(const z of [dry,{...wet,stable:false}])assert.deepEqual(advance(open,z,DAY).state,open);
 assert.ok(advance(open,{...wet,stable:false},DAY,{stableOnly:false}).extentMol>0);
 for(const x of [begin({fayaliteMol:0}),begin({acidMol:0})])assert.deepEqual(advance(x,warm,DAY).state,x);
 for(const p of [{maxExposedAreaM2:0},{enabled:false}])assert.deepEqual(advance(open,warm,DAY,p).state,open);
});
test('trace-liquid and temperature beyond envelope never trigger change',()=>{
 for(const z of [{...wet,liquidKg:1e-8},{...wet,tempK:240},{...warm,tempK:350}])assert.deepEqual(advance(open,z,DAY).state,open);
 assert.throws(()=>advance(open,{...wet,waterActivity:null},DAY));assert.throws(()=>advance(open,wet,DAY*2));
 assert.throws(()=>advance(open,wet,DAY,{pH:null}));
});
test('split-step at fixed boundary exact; finite acid or finite mineral limit',()=>{
 let r=open;
 for(let i=0;i<24;i++)r=advance(r,warm,3600).state;
 const one=advance(open,warm,DAY).state;
 for(const k of Object.keys(r))norm(r[k],one[k],1e-13);
 for(const [s,n]of [[begin({acidMol:.000001}),.00000025],[begin({fayaliteMol:.000001}),.000001]]){
  const step=advance(s,warm,DAY);norm(step.extentMol,n,1e-13);
  assert.ok(step.state.acidH>=0&&step.state.fayalite>=0);
  assert.ok(Math.max(...Object.values(step.atomResidualMol).map(Math.abs))<1e-10);
 }
});
test('dry after a pulse retains products but never counts a new release',()=>{
 const s=advance(open,wet,DAY).state;const frozen=advance(s,dry,DAY);
 assert.equal(frozen.extentMol,0);assert.deepEqual(frozen.state,s);
});
const ctx=await canonical();
test('actual archive: onset is a cold pore-scale brine, not a new mineral inventory',()=>{
 const snap=ctx.read(44),z=fromView(snap,'hellas');
 assert.equal(z.stable,true);norm(z.liquidKg,.7633458556888917);norm(z.tempK,252.05);
 assert.ok(z.saltMassFraction>=.23&&z.poreKg===z.liquidKg);
 assert.equal(snap.geochemistry.sites[1].pH,null);assert.equal(snap.geochemistry.sites[1].redoxEnergyJm2,null);
 assert.ok(Object.values(snap.geochemistry.sites[1].elements).every(v=>v.availableMolM2===null));
 assert.equal(fromView(ctx.read(43),'hellas').liquidKg,0);
 const b=JSON.stringify(snap);advance(open,z,DAY);assert.equal(JSON.stringify(snap),b);
});
test('interpolation uncertainty is not physical drying; explicit tolerance checks pressure and liquid',()=>{
 const z=fromView(ctx.read(45.5),'hellas'),left=fromView(ctx.read(45),'hellas'),right=fromView(ctx.read(46),'hellas');
 assert.ok(left.stable&&right.stable&&!z.stable);
 assert.equal(condition(z,1e-6,true,0),'liquid-not-retained');assert.equal(condition(z,1e-6,true,.02),'eligible');
 assert.equal(condition({...z,pressureMbar:0},1e-6,true,.02),'liquid-not-retained');
 assert.equal(condition(dry,1e-6,true,.02),'absent-or-below-screen');
});
test('historical cut no future boundary reads; raw result deterministic upon archive revisits',()=>{
 let maxDay=-1;const adapter={read:d=>{maxDay=Math.max(maxDay,d);return ctx.read(d);}};
 const a=replay(adapter,{toDay:45.1,siteId:'hellas'}),b=replay(ctx,{toDay:45.1,siteId:'hellas'});
 assert.deepEqual(a,b);assert.ok(maxDay<45.1);
 const earlier=replay(ctx,{toDay:43,siteId:'hellas'}).sites.hellas;assert.equal(earlier.contact.retainedDays,0);norm(earlier.cases.reference.ironReleasedMg,0);
 const h=a.sites.hellas;assert.ok(h.contact.wetDays>h.contact.retainedDays);
 const twice=replay(ctx,{toDay:45.1,siteId:'hellas'});assert.deepEqual(twice,a);
});
test('contact integral converges for first pulse; long wet finite inventory and no later calendar feeds',()=>{
 const a=replay(ctx,{toDay:60,stepDays:.25,siteId:'hellas'}).sites.hellas;
 const b=replay(ctx,{toDay:60,stepDays:1/24,siteId:'hellas'}).sites.hellas;
 norm(a.contact.retainedDays,b.contact.retainedDays,1e-8);
 norm(a.cases.reference.ironReleasedMg,b.cases.reference.ironReleasedMg,.000003);
 const c=replay(ctx,{toDay:1460,siteId:'hellas'}).sites.hellas,d=replay(ctx,{toDay:3652,siteId:'hellas'}).sites.hellas;
 assert.ok(c.contact.retainedDays>100);assert.equal(c.cases.reference.ledger.acidH,0);
 assert.deepEqual(c.cases.reference.ledger,d.cases.reference.ledger);
 norm(c.contact.retainedDays,d.contact.retainedDays);
 assert.ok(d.cases.reference.initialVsFinalResidualMol<1e-10);
});
