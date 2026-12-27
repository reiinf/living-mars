import fs from 'node:fs';
import path from 'node:path';
import {pathToFileURL,fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto';
const sha=b=>createHash('sha256').update(b).digest('hex');
const repo=path.resolve(process.argv[2]||process.env.MARS_REPO||fileURLToPath(new URL('../../frozen-v7/',import.meta.url)));
const b=fs.readFileSync(path.join(repo,'data/world.json'));
const worldSHA256=sha(b);
if(worldSHA256!=='fb088a9ba2aa981c5ca3d2aa80f9f9c66141cd9dcbfd46d36f87fe9e92c81361')throw Error('Requires exact 0.9.16/VII');
const hashes={};
function pin(rel){
 if(hashes[rel])return;const bytes=fs.readFileSync(path.join(repo,rel));hashes[rel]=sha(bytes);
 for(const m of bytes.toString().matchAll(/(?:from\s*|import\s*)['"](\.\.?\/[^'"]+\.js)['"]/g))pin(path.posix.normalize(path.posix.join(path.posix.dirname(rel),m[1])));
}
pin('src/world.js');
if(hashes['src/world.js']!=='8ef0134c3a5f1d15279fa65268e86cd6a6e8fa5168f4e9019df42b532cf8d013')throw Error('Engine changed');
const {createWorld,DAY,SITES}=await import(pathToFileURL(path.join(repo,'src/world.js')));
const i=SITES.findIndex(s=>s.id==='hellas'),w=createWorld(JSON.parse(b));
const rows=[];
for(let age=0;age<=1400;age++){
 const s=w.sample(w.epoch+age*DAY),h=s.hydrology.sites[i],d=h.diagnostics;
 if(s.sites[i].life!==0||s.geochemistry.sites[i].redoxAvailable!==null)throw Error('Unexpected change');
 rows.push([h.groundTempC+273.15,h.liquid,d.exposedLiquidKgM2,d.waterActivity,s.atmosphere.diagnostics.species.o2.moleFraction*d.localPressureMbar*100,d.localPressureMbar*100]);
}
const head={edition:'0.9.16/VII',epochMs:w.epoch,region:'hellas',worldSHA256,sourceSHA256:hashes,totalWaterKg:24,stepEarthDays:1,columns:['T_K','liquid_kg','exposed_kg','aw','wellMixedLocalO2_Pa','localPressure_Pa']};
console.log(JSON.stringify(head).slice(0,-1)+',"rows":[\n'+rows.map(r=>JSON.stringify(r)).join(',\n')+'\n]}');
