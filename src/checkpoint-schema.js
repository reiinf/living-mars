// Sparse deterministic cache schema, not a physical model or a state authority.
export const CHECKPOINT_SCHEMA='living-mars-checkpoints-v1';
export const CHECKPOINT_STRIDE=128;
export const CHECKPOINT_CAP=36525;
export const CHECKPOINT_ENGINE_PATHS=Object.freeze([
 'src/airclimate.js','src/atmosphere.js','src/climate.js','src/co2-response.js',
 'src/geochemistry.js','src/geology.js','src/hydroclimate.js','src/hydrology-coupled.js','src/hydrology.js',
 'src/nacl-liquidus.js','src/observation-clock.js','src/solar.js','src/species-escape.js','src/world.js'
]);

// Runtime compatibility probe (necessary, not a proof of portability over every
// IEEE transcendental argument). Incompatible libm/V8 engines replay locally.
import {createWorld,DAY} from './world.js';
export function mathFingerprintInput(spec){
 const x=[],w=createWorld(spec);
 for(const d of [0,1,2,7,16,42,70,128])x.push(w.checkpoint(d));
 for(let d=0;d<=CHECKPOINT_CAP;d+=113)x.push(Math.sin(d*.27),Math.sin((d+1)*.14-.3336),Math.exp(-d/6552.3),Math.log1p(d/1200),Math.pow(1+d/6552.3,.73));
 for(const f of [.125,.33333,.9])x.push(w.sample(w.epoch+(64+f)*DAY));
 return JSON.stringify(x);
}
