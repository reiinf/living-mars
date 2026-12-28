import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
import {fixed,getCSV} from './fixed.mjs';
const here=path.dirname(fileURLToPath(import.meta.url)),src=[path.join(here,'../ice/ice.mjs'),path.join(here,'../mars-q14-ice/ice.mjs')].find(x=>fs.existsSync(x));
if(!src)throw Error('Missing Q14 ice optics peer');
const {surfaceOptics,dataSha}=await import(pathToFileURL(src).href);
const eps=x=>({iceEmissivity:surfaceOptics(x,{kind:'iceBands'}).iceEmissivity});
const ice=x=>surfaceOptics(x,{kind:'iceBands'});
const fFine=x=>surfaceOptics(x,{kind:'thinUniform',r:100});
const fMedium=x=>surfaceOptics(x,{kind:'thinUniform',r:1000});
// Conditional grain sizes, chosen by physical scale not fitted to holdout.
// Actual Lambert-to-ground inversion and snow geometry remain uncertain.
const a=fixed(getCSV(),{baseline:{},epsOnly:{surfaceOptics:eps},frostOptics:{surfaceOptics:ice},thinUniform100um:{surfaceOptics:fFine},thinUniform1mm:{surfaceOptics:fMedium}},{lw:true});
console.log(JSON.stringify({...a,sourceIceSHA:createHash('sha256').update(fs.readFileSync(src)).digest('hex'),mieDataSHA:dataSha,note:'Frost near latitudes |lat|>=60; MCS Table 1 broadband emissivity, conditional inversions of aerosol-attenuated TOA albedo; optical mass saturation only SW; actual snow coverage not measured.'},null,2));
