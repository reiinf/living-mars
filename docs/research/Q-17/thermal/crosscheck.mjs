// Feed a Python-standard-library oracle's step states to the foreign Q17 JavaScript solver.
// The oracle solves by forward elimination/Dirichlet response and residual bisection; the tested
// JS column eliminates from the insulated bottom and uses Newton. Hourly forcing is supplied identically.
import fs from 'node:fs'; import path from 'node:path'; import {spawnSync} from 'node:child_process'; import {fileURLToPath,pathToFileURL} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url)); const mdl=[process.env.Q17_MODEL,path.join(here,'../model'),path.join(here,'../mars-q17-model')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'column.mjs')));
if(!mdl)throw Error('Set Q17_MODEL');const dep=n=>import(pathToFileURL(path.join(mdl,n)));
const {newColumn,step}=await dep('column.mjs'),{tf}=await dep('radiation.mjs');
const z=spawnSync('python3',[path.join(here,'thermal.py'),'for-js'],{encoding:'utf8',maxBuffer:2**23});if(z.status!==0)throw Error(z.stderr);const fx=JSON.parse(z.stdout);
const r={fixtures:0,steps:0,maxTsDifferenceK:0,maxMassDifferenceKgM2:0,maxFluxMassDifferenceKgM2:0,maxCO2SaturationTableDifferenceK:0,maxIndependentAbsoluteResidualJm2:0,maxMainAbsoluteResidualJm2:0,maxQ15DailyReplayIceDifferenceKgM2:0,maxQ15DailyReplayTemperatureDifferenceK:0};const add=(k,x)=>{r[k]=Math.max(r[k],Math.abs(x));};
for(const x of fx){const c=newColumn(x.init,x.m,{grid:x.grid,dt:x.dt,inertia:x.I}),Tp=tf(x.pCO2);add('maxCO2SaturationTableDifferenceK',Tp-x.Tf);r.fixtures++;
 for(const [solar,Ts,dm,m,res] of x.ss){const v=step(c,{solar,down:x.down,H:x.H,air:x.air,Tf:x.Tf,eps:x.eps});add('maxTsDifferenceK',v.Ts-Ts);add('maxMassDifferenceKgM2',c.m-m);add('maxFluxMassDifferenceKgM2',v.dm-dm);add('maxMainAbsoluteResidualJm2',v.residual);add('maxIndependentAbsoluteResidualJm2',res);r.steps++;
 if(x.fromQ15){add('maxQ15DailyReplayIceDifferenceKgM2',c.m-x.q15EndM);add('maxQ15DailyReplayTemperatureDifferenceK',v.Ts-x.q15EndT);}}
}
if(r.steps!==8*(1+48+96)||r.maxTsDifferenceK>1e-8||r.maxMassDifferenceKgM2>1e-8||r.maxIndependentAbsoluteResidualJm2>2e-5||r.maxMainAbsoluteResidualJm2>2e-5||r.maxCO2SaturationTableDifferenceK>2e-6||r.maxQ15DailyReplayIceDifferenceKgM2>1e-5||r.maxQ15DailyReplayTemperatureDifferenceK>2e-6)throw Error(JSON.stringify(r));
fs.writeFileSync(path.join(here,'crosscheck.json'),JSON.stringify(r,null,2)+'\n');console.log(JSON.stringify(r));
