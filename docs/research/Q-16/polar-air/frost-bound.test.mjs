import test from 'node:test';import assert from 'node:assert/strict';import fs from 'node:fs';import {createHash} from 'node:crypto';
import {xFromMass,massFromX,polarNight,darkBand,pFraction,tfPa,flux,allocate,neutralH} from './frost-bound.mjs';
const a=(x,y,t=1e-10)=>assert(Math.abs(x-y)<=t,`${x} ≠ ${y}`);
const band=[{lat:80,lo:75,hi:85,w:.03,pFactor:1},{lat:-80,lo:-85,hi:-75,w:.03,pFactor:1},{lat:0,lo:-10,hi:10,w:.94,pFactor:1}];
const opt={PdryMbar:6,ncMbar:.2283005,mNC:33.03,bands:band,ls:270,ice:[200,0,0],scenario:{northEF:8,northKm:2,southEF:7}};
test('mole fraction vs mass fraction conversions, neutral density/velocity',()=>{
 for(const x of [0,.043,.258,.344,.9,1])a(xFromMass(massFromX(x,33),33),x);
 assert(massFromX(.344,33)<.344);
 const o={pPa:600,T:150,xNC:.043,mNC:33.03,U:5};a(neutralH({...o,U:10}),2*neutralH(o));a(neutralH({...o,pPa:300}),.5*neutralH(o));
});
test('true polar night entire band and finite basal thickness',()=>{
 assert(polarNight(80,270));assert(!polarNight(80,90));assert(!polarNight(64.5,270));assert(darkBand(band[0],270));assert(!darkBand({lo:64.5,hi:70},270));
 a(pFraction(.8),1-Math.exp(-.8/11));assert(pFraction(2)<.17);
});
test('composition redistribution conserves existing mass, no enhancement outside prescribed layer',()=>{
 const x=allocate(opt);assert(x.known);a(x.residualMbar,0);a(x.CO2residualMbar,0);a(x.rows[0].specifiedX,.344);a(x.rows[0].fraction,pFraction(2));assert(x.rows[1].surfaceX<x.globalX);assert(x.rows[0].pCO2Pa<x.rows[0].pCO2BaselinePa);assert(tfPa(x.rows[0].pCO2Pa)<tfPa(x.rows[0].pCO2BaselinePa));
 const t=allocate({...opt,ice:[0,0,0]});a(t.rows[0].surfaceX,t.globalX);assert.equal(t.rows[0].fraction,0);
 const unsupported=allocate({...opt,ncMbar:.000001});assert.equal(unsupported.known,false);
 const y=allocate({...opt,ls:90,ice:[0,100,0]});a(y.rows[1].fraction,1);a(y.rows[1].specifiedX,.301);
 const c=allocate({...opt,scenario:{northEF:0,northKm:0,southEF:0}});for(const r of c.rows)a(r.pCO2Pa,r.pCO2BaselinePa);
 assert.throws(()=>allocate({...opt,scenario:{northEF:8,northKm:10,southEF:7}}));
});
test('sensible heat is exactly antisymmetric, no additional source',()=>{
 for(const T of [130,150,170])for(const H of [0,.09,.18,2]){const v=flux(H,150,T);a(v.surface+v.air,0);a(v.surface,H*(T-150));}assert.throws(()=>flux(-1,150,160));
});
test('actual archived samples and exact independent pressure coverage evidence',()=>{
 const read=p=>fs.readFileSync(new URL(p,import.meta.url)),r=JSON.parse(read('./ro-profiles.json')),m=JSON.parse(read('./ro-manifest.json')),z=JSON.parse(read('./frozen-results.json'));
 const sha=createHash('sha256').update(read('./ro-samples.tar.gz')).digest('hex');assert.equal(sha,r.archiveSHA256);assert.equal(r.profiles.length,57);assert.equal(m.profiles.length,57);assert.equal(r.rejects.length,0);assert.equal(new Set(m.profiles.map(x=>x.stratum)).size,19);assert.equal(r.profiles.filter(x=>x.nearSupported).length,0);assert.equal(r.profiles.filter(x=>x.layers.lower.coverage>=.8).length,46);
 for(const o of Object.values(z.scenarios)){assert.equal(o.failedDays,0);assert(o.maxNCAndCO2MassErrorMbar<1e-10);for(const h of Object.values(o.hemisphere)){assert(h.energyLedgerResidual<1e-12);assert(h.maxFrozenSurfaceFloorMismatchK<2e-6);}}
 const h=z.scenarios.strongEnvelope.hemisphere;a(h.north.energyEquivalentE15kg.combined,.22368629417562919,1e-8);a(h.south.energyEquivalentE15kg.combined,.20356321320582438,1e-8);
});
