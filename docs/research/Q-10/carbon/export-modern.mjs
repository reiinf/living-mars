// Independent modern analog only; not a new H₂O energy supply. 12th Mars year, eccentric orbit.
import fs from 'node:fs';import {KG,YEAR,init,step,geometry,sumQ,caps} from './carbon.mjs';import {mola,canonicalQ} from './validate.mjs';
const selected=JSON.parse(fs.readFileSync(new URL('./calibration.json',import.meta.url))).selected;
const s=init(mola,{...canonicalQ,co2:2.83e16/KG},{...selected,orbit:'modern'}),out=['model_day,midstep_Ls_deg,'+s.bands.map(b=>'CO2ice_kg_m2_lat_'+b.lo+'_'+b.hi).join(',')];
for(let d=0;d<12*YEAR;d++){let ls=step(s);if(d>=11*YEAR)out.push([d-11*YEAR+1,ls.toFixed(5),...s.cols.map(c=>c.m.toFixed(6))].join(','));}
console.log(out.join('\n'));
