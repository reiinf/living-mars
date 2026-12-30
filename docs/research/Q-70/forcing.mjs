// Actual Q11 modern orbit, finite-area solar, MOLA geometry and frozen VIII inert inventory.
import fs from 'node:fs';
import {makeGrid,orbit,dailySolar,YEAR,DAY,dryReference} from '../Q-11/energy/thermal.mjs';
import {mesh,parts,psat,tf} from '../Q-11/carbon/twolayer.mjs';
import {openAtmosphere} from '../frozen-v8/src/atmosphere.js';
const n=Number(process.argv[2]||36),steps=Number(process.argv[3]||2748),mola=fs.readFileSync(new URL('../../../assets/mola-height.bin',import.meta.url));
const b=makeGrid(n),m=mesh(mola,n),q=openAtmosphere(6.36,.008268,260).air,dt=YEAR/steps;
const norm=Array.from({length:steps},(_,j)=>{let o=orbit((j+.5)*dt);return [o.ls,o.swNormal,...dailySolar(b,o.ls,o.swNormal)]});
const end=Array.from({length:steps},(_,j)=>orbit((j+1)*dt).ls);
console.log(JSON.stringify({n,steps,dtSeconds:dt*DAY,yearDays:YEAR,grid:m,noncondensables:parts(q),species:q,normal:norm,end,dryReference:dryReference()}));
