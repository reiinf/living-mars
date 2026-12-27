// Out-of-sample, global validation, after model selection. No parameter tuning.
// The original Smith et al. 2009, DOI 10.1029/2008JE003267, Table 5, estimates
// oscillations about the mean, not an absolute opening inventory or local barometer.
import {readFileSync} from "node:fs";import {KG,YEAR,init,step,caps,sumQ} from './carbon.mjs';import {mola,canonicalQ} from './validate.mjs';
export function globalGravity(){const s=init(mola,{...canonicalQ,co2:2.83e16/KG},JSON.parse(readFileSync(new URL('./calibration.json',import.meta.url))).selected),r=[];
 for(let i=0;i<YEAR*12;i++){const ls=step(s);if(i>=YEAR*11)r.push([ls,...caps(s),sumQ(s.q)]);}r.sort((a,b)=>a[0]-b[0]);const a=[r.at(-1).map((z,j)=>j?z:z-360),...r,r[0].map((z,j)=>j?z:z+360)];
 let at=0,grid=[];for(let x=0;x<360;x++){while(a[at+1][0]<x)at++;const f=(x-a[at][0])/(a[at+1][0]-a[at][0]);grid.push(a[at].map((z,j)=>(z+f*(a[at+1][j]-z))*KG/1e15));}
 const amps=index=>[1,2,3,4].map(n=>{let c=0,s=0;for(let x=0;x<360;x++){let t=x*Math.PI/180*n;c+=grid[x][index]*Math.cos(t)/180;s+=grid[x][index]*Math.sin(t)/180;}return Math.hypot(c,s);});
 const o={north:[1.534,.486,.192,.086],south:[3.058,.917,.125,.018],globalAir:[1.524,1.42,.067,.0537]};
 return {units:'amplitude ×10^15 kg; projected onto uniform solar longitude, not uniform time',gravityAbsoluteHarmonics:o,modelAbsoluteHarmonics:{north:amps(1),south:amps(2),globalAir:amps(3)},role:'additional exploratory independent comparison; published retrieval has weak atmospheric GCM prior; cap geometry uses TES and MOLA; do not use formal fit sigma as total physical uncertainty'};}
if(process.argv[1]?.endsWith('gravity.mjs'))console.log(JSON.stringify(globalGravity(),null,2));
