// Q330 independent snapshot & arithmetic audit. No climate integration or network.
// Usage: node independent-review.mjs REPO PUBLIC_INPUT_DIRECTORY
import fs from 'node:fs';
import zlib from 'node:zlib';
import crypto from 'node:crypto';
import path from 'node:path';
import assert from 'node:assert/strict';
import {pathToFileURL} from 'node:url';
const [repo,base]=process.argv.slice(2).map(p=>path.resolve(p));
const read=(dir,f)=>fs.readFileSync(path.join(dir,f)),sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const codec='docs/research/Q-281/graph-codec.mjs';
for(const [f,h] of [[codec,'790c34a1b7c39a7a5f46437f9a0bdfd7283c0b8df6a92ccf22a7703f71267da6'],['src/co2-response.js','40c319b78af54cab5c31e61fb074ec1dada9bf3e01fa19a0cd21d7eb1be06d6c'],['src/airclimate.js','42dc94fd3539918bf2dbc9ad82d92203a5162c6eadc1d88b0571c03aa4aa4157'],['src/world.js','b74c7febe56c3533bea6b57f827154665b92a761ded62e09b111600d6e1c7869']])assert.equal(sha(read(repo,f)),h);
const {decodeFragment}=await import(pathToFileURL(path.join(repo,codec)).href);
const release=read(base,'release.json');assert.equal(sha(release),'8ebc9c7e2c64621e67c4155853fbe0b8a6547edde98a06019b9573888fd0dd6f');
const rel=JSON.parse(release),trBytes=read(base,'transport-pin.mjs'),tr=JSON.parse(trBytes.toString().trim().match(/Object\.freeze\((.*)\);$/)[1]);
assert.equal(sha(trBytes),rel.files.find(x=>x.path==='src/transport-pin.mjs').sha256);
assert.equal(tr.sourceCommit,rel.sourceCommit);assert.equal(tr.identity,rel.identity);
const group=tr.groups.find(x=>x.index===35),blob=read(base,'group.bin');assert.equal(sha(blob),group.sha256);assert.equal(sha(blob),'30a6d57964adbef11b29cfc5b4e37891173b2cb11d44928ded5a8bceb618c598');
const frag=decodeFragment(zlib.gunzipSync(blob),undefined,group);
const memo=new Map;
function expand(n){if(memo.has(n))return memo.get(n);const [sid,...vals]=frag.nodes[n];const v=vals.map(x=>Array.isArray(x)?expand(x[0]):x);const o=sid===-1?v:Object.fromEntries(frag.shapes[sid].map((k,i)=>[k,v[i]]));memo.set(n,o);return o;}
const row=frag.frames.find(x=>x[1]===Date.parse('2027-01-02T12:20:00.000Z'));assert.equal(row[0],1818417956595);
const st=expand(row[2]),d=st.daily,co2=st.atmosphere.diagnostics.species.co2;
const eq=p=>Math.sqrt(Math.sqrt(109.9125/5.670374419e-8*(1+.003*(100*p)**.4551)));
const p=d.greenhouseCO2Mbar,q=Math.min(100,Math.max(6,p)),fit=eq(q)-eq(6.36*.955),tail=.017*(p-q),k=.012*d.weather;
assert.ok(Math.abs(d.greenhouse-(fit+tail)*k)<1e-12);assert.ok(Math.abs(d.heat+d.greenhouse+d.cooling-d.temperature)<1e-12);
const sensitivity=[];
for(const bias of [5,10])for(const days of [1,30,100])sensitivity.push({bias,days,low:bias*(-Math.expm1(days*Math.log1p(-.012*.84))),high:bias*(-Math.expm1(days*Math.log1p(-.012*1.08)))});
const f=(co2.moleFraction+(1-co2.moleFraction)*.75)/(.95+.05*.75),sites=st.hydrology.sites.map((a,i)=>({name:['valles','hellas','olympus'][i],p:a.diagnostics.localPressureMbar,airC:a.diagnostics.localTempC,groundC:a.groundTempC,meltC:a.diagnostics.meltPointC,liquid:a.liquid,exposed:a.diagnostics.exposedLiquidKgM2}));
const domain=[{name:'global',p:st.pressure},...sites].map(({name,p})=>({name,p,midpointEffective:p*f/2,bottomEffective:p*f,conditionalMassFractionAbove200mbar:Math.max(0,1-200/(p*f))}));
console.log(JSON.stringify({release:rel.generatedUtc,frame:{age:st.age,pTotal:st.pressure,co2,xCO2:co2.moleFraction,temperatureC:st.temp},temperatureArithmetic:{followingWholeStepCO2:p,k,fit,tail,totalTarget:fit+tail,tailDaily:tail*k,greenhouseDaily:(fit+tail)*k,heat:d.heat,cooling:d.cooling,net:d.heat+d.greenhouse+d.cooling},sensitivity,sites,domain,noOLR:'No independently matched profile/OLR reference; no climate validation inferred.'},null,2));
