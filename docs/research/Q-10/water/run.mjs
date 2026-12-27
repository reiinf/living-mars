import {readFile,writeFile} from 'node:fs/promises';import {createHash} from 'node:crypto';
import {resolve} from 'node:path';import {pathToFileURL} from 'node:url';
import {C,AREA,experiment,genesis,measure,step,orbit,airDiagnostic} from './water.mjs';
const arg=process.argv.slice(2),root=arg.find(x=>!x.startsWith('--'));const rows={};
const list={standard:{},thin70um:{depthM:.000070},threeMm:{depthM:.003},thick30mm:{depthM:.03},
  closed:{exchange:false,transport:false},aggressiveMix:{mixDays:12},noPerennialSouthThermostat:{southTrap:false},noSouthExposedPatch:{exposureS:0}};
for(const [id,opt] of Object.entries(list)){
  const r=experiment(opt,id==='standard'?20:4);rows[id]={year1:r.stats[0],year3:r.stats[2],last:r.stats.at(-1),closure:r.closure};
}
const half=experiment({},3,{dtDay:.5});rows.halfStep={year3:half.stats[2],closure:half.closure};
const ref=genesis(),skinKg=C.na*C.ice*.00007;
const result={schema:'mars-q10-global-water-lab-v1',basis:{areaM2:AREA,g:C.g,bulkPolarWaterKg:ref.inv.bulkIceKg,
  activePolarKg:ref.inv.withdrawnSurfaceKg,canonicalColumnKgExcluded:34,
  referenceAtmosphereKg:ref.initialAirKg,northLateSummerConditionalSkinKg:skinKg,skinShareOfSmithExcursion:skinKg/1.5e12,
  justNorthDepthForSmithExcursionM:1.5e12/(C.na*C.ice),smithEquivalentPressureRangePa:[1e12,2.5e12].map(m=>C.g*m/AREA),
  endingCondition:'unknown accessibility; a layer is not replenished at New Year'},modern:rows};
if(root||arg.includes('--frozen-v7')){
  const {gunzipSync,gzipSync}=await import('node:zlib');
  const hash=b=>createHash('sha256').update(b).digest('hex');
  const sha='fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361';
  const baseURL=new URL('inputs/v7-midpoints.f64le.gz',import.meta.url),metaURL=new URL('inputs/v7-provenance.json',import.meta.url);
  let profile;
  if(root){
    const raw=await readFile(resolve(root,'data/world.json'));if(hash(raw)!==sha)throw Error('wrong canonical world.json: '+hash(raw));
    const {createWorld,DAY}=await import(pathToFileURL(resolve(root,'src/world.js')).href);const world=createWorld(JSON.parse(raw));
    profile=Buffer.alloc(1374*4*8);
    for(let i=0;i<1374;i++){const t=world.sample(world.epoch+(i+.5)*DAY),gas=t.atmosphere.diagnostics,
      row=[t.temp,t.pressure,gas.meanMolarMass,gas.species.co2.partialMbar];row.forEach((v,j)=>profile.writeDoubleLE(v,(4*i+j)*8));}
    if(arg.includes('--prepare-fixture')){
      const files=new Map();async function visit(rel){if(files.has(rel))return;const content=await readFile(resolve(root,rel));files.set(rel,hash(content));
        for(const m of content.toString().matchAll(/(?:import|from)\s*['"](\.\/?[^'"]+\.js)['"]/g)){
         const path=await import('node:path');await visit(path.posix.normalize(path.posix.join(path.posix.dirname(rel),m[1])));}}
      await visit('src/world.js');
      await writeFile(baseURL,gzipSync(profile,{level:9}));
      await writeFile(metaURL,JSON.stringify({commit:'c501226ec24ef4325d27e4b5ef11c6314d1b44ea',worldSha256:sha,
        columns:'1374 daily midpoint rows × Float64LE: temp °C, dry pressure mbar, dry mean molar mass g/mol, CO2 partial mbar',rawSha256:hash(profile),modules:Object.fromEntries(files)},null,2)+'\n');
    }else if(hash(profile)!==JSON.parse(await readFile(metaURL)).rawSha256)throw Error('dry forcing differs from frozen commit');
  }else{
    profile=gunzipSync(await readFile(baseURL));const m=JSON.parse(await readFile(metaURL));if(m.worldSha256!==sha||profile.length!==1374*32||hash(profile)!==m.rawSha256)throw Error('frozen profile mismatch');
  }
  // Drive four separated sensitivities from the same existing V7 sample; no handoff into the physical world.
  const sides={control:genesis(),pressureOnly:genesis(),heatOnly:genesis(),both:genesis()};
  const snaps={},phaseBoundary=28.43689014807569;
  for(let di=1;di<=1374;di++){
    const row=Array.from({length:4},(_,j)=>profile.readDoubleLE(32*(di-1)+8*j)), t={temp:row[0],pressure:row[1]},
      dry={dryPa:row[1]*100,dryMolarKg:row[2]*.001,pCO2Pa:row[3]*100},heat={deltaK:t.temp+63};
    for(const [id,s] of Object.entries(sides)){
      if(s.invalid)continue;
      try{step(s,1,{ls0:phaseBoundary,...(id==='pressureOnly'||id==='both'?dry:{}),...(id==='heatOnly'||id==='both'?heat:{})});}
      catch(e){if(!String(e.message).startsWith('ice-only experiment'))throw e;s.invalid={day:di,reason:e.message};}
    }
    if([1,60,65,68,72,90,120,180,365,687,1374].includes(di))snaps[di]={middayCanonicalDryPressureMbar:t.pressure,middayCanonicalTempC:t.temp,model:Object.fromEntries(Object.entries(sides).map(([k,s])=>[k,s.invalid||measure(s)]))};
  }
  result.shadow={inputSha256:sha,endDay:1374,canonicalFeedback:false,markers:snaps};
}
const out=JSON.stringify(result,null,2);if(arg.includes('--write'))await writeFile(new URL('results.json',import.meta.url),out+'\n');else console.log(out);
