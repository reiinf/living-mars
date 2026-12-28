// Q17 independent seasonal initial-condition stress using the exact main Q17 operator.
// Two paired + six exploratory repeats of the *prescribed* 687 Earth-day Q15 atmosphere, 24 mapped columns, continuous physical
// local solar time. Controlled twins isolate warm-start from local-hour shift at year boundaries.
import fs from 'node:fs'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url'; import {createHash} from 'node:crypto';
const dir=path.dirname(fileURLToPath(import.meta.url)); const find=(cwd,alts,needle)=>[cwd,...alts.map(x=>path.resolve(dir,x))].filter(Boolean).find(x=>fs.existsSync(path.join(x,needle)));
const mdl=find(process.env.Q17_MODEL,['../model','../mars-q17-model'],'column.mjs');
const mapdir=find(process.env.Q17_MAPDIR,['../map','../mars-q17-map'],'sectors.json');
if(!mdl||!mapdir)throw Error('Set Q17_MODEL and Q17_MAPDIR');
const dep=n=>import(pathToFileURL(path.join(mdl,n))); const {step,newColumn,thickness}=await dep('column.mjs'),{subSolar,flux,tf,DAY,SOL}=await dep('radiation.mjs'),{readFixture}=await dep('run.mjs');
const f=readFixture(),mapbuf=fs.readFileSync(path.join(mapdir,'sectors.json')),hash=b=>createHash('sha256').update(b).digest('hex'),map=JSON.parse(mapbuf).sectors.sort((a,b)=>a.bandIndex-b.bandIndex||a.lonEastDeg-b.lonEastDeg);
const N=48,dt=DAY/N,Tr=150;const energy=c=>c.T.reduce((s,t,j)=>s+(t-Tr)*c.C[j],0);
const lin=x=>{const parent=f.bands[x.band].openingGround,ds=thickness;let o=0;const mids=ds.map(v=>{const c=o+v/2;o+=v;return c;});o=0;let k=0;
 for(let j=0;j<2;j++){const h=ds[j],n=[32,8][j];const slope=(parent[1]-parent[0])/(mids[1]-mids[0]);for(let z=0;z<n;z++,k++) x.c.T[k]=parent[j]+slope*(.5*h*((2*z+1)/n-1));o+=h;}
};
const init=linear=>map.map((s,i)=>{const band=s.bandIndex-6,x=f.bands[band];const mix=(v,c,fill)=>v*c+(1-c)*fill;
 const I=mix(s.thermalInertia,s.thermalInertiaCoverage,100),a=mix(s.bareAlbedo,s.bareAlbedoCoverage,.3),pf=s.pFactorRelative,w=s.globalAreaFraction;
 const c=newColumn(x.openingGround,x.openingMass,{inertia:I,dt:dt,grid:1});const q={band,w,c,a,pf,lonIndex:i%12},E0=energy(c);if(linear)lin(q);
 if(Math.abs(energy(c)-E0)>1e-5||x.openingMass!==0)throw Error('initial increment was not heat/mass neutral');return q;});
const meanm=x=>x.reduce((s,z)=>s+z.w*z.c.m,0)/area, maxiv=(x,y,j)=>Math.max(...x.map((v,i)=>Math.abs(v.c.T[j<0?v.c.T.length+j:j]-y[i].c.T[j<0?y[i].c.T.length+j:j])));
const area=map.reduce((s,z)=>s+z.globalAreaFraction,0);const first=init(false),alt=init(true), total=f.gas0KgGlobalM2+f.otherIce0KgGlobalM2+area*meanm(first);
let ext=f.otherIce0KgGlobalM2, minGas=Infinity,maxResidual=0,snapshot=[],rows=[],fresh;
for(let year=0;year<8;year++){
 if(year===1)fresh=init(false);const variants=year===0?[first,alt]:year===1?[first,fresh]:[first];
 const localPhase=year*687*DAY/SOL, phaseH=24*(localPhase%1),series=variants.map(()=>[]),Kdiff=[],Mdiff=[];
 for(let day=0;day<687;day++){
 const l=f.bands.map(g=>subSolar(g.meta,f.ls[day],day,g.rows[day][5],N,phaseH)); const ext0=ext,ext1=f.otherIceKgGlobalM2[day];
 for(let s=0;s<N;s++){
   const extNow=ext0+(s+1)/N*(ext1-ext0);
   for(const vv of variants){for(const z of vv){const i=z.band,d=f.bands[i].rows[day],k=8*(s*12+z.lonIndex),r=l[i],c=z.c;
     const x=step(c,{solar:flux(r.q,k,r.op,z.a,c.m),down:d[6],H:d[3]*z.pf,air:d[4],Tf:tf(d[2]*z.pf),eps:(.96+.87*c.m)/(1+c.m)});maxResidual=Math.max(maxResidual,Math.abs(x.residual));}
     const remains=total-extNow-area*meanm(vv);if(remains<0)throw Error('no finite gas');minGas=Math.min(minGas,remains);
   }
 }
 ext=ext1;const mean=variants.map(meanm);series.forEach((v,i)=>v.push(mean[i]));
 if(year<2){Kdiff.push(maxiv(variants[0],variants[1],0));Mdiff.push(Math.max(...variants[0].map((v,i)=>Math.abs(v.c.m-variants[1][i].c.m))));}
 if(year<2 && [0,2,6,29,89,179,339,499,686].includes(day))snapshot.push({year:year+1,earthDay:day+1,ls:f.ls[day],iceMean:mean,surfaceMaxAbsDeltaK:Kdiff.at(-1),localMaxAbsMassDeltaKgM2:Mdiff.at(-1),deepestMaxAbsDeltaK:maxiv(variants[0],variants[1],-1)});
 }
 rows.push({year:year+1,startingSolPhaseHours:phaseH,twin:year===0?'piecewise vs energy-preserving linear interpolation upper 12cm':year===1?'continuation vs fresh Q15 initial state with EXACT SAME year2 solar phase':null,peaks:series.map(a=>{let peak=Math.max(...a),d=a.indexOf(peak);return {kgM2:peak,earthDay:d+1,ls:f.ls[d]};}),maxDeltaMeanKgM2:year<2?Math.max(...series[0].map((x,i)=>Math.abs(x-series[1][i]))):null,maxDeltaLocalKgM2:year<2?Math.max(...Mdiff):null,maxDeltaLocalSkinK:year<2?Math.max(...Kdiff):null,endMeanIceKgM2:series[0].at(-1),deepEndAvgK: first.reduce((s,z)=>s+z.w*z.c.T.at(-1),0)/area});
}
const out={name:'Q17 seasonal initialization/repeat-forcing stress; standalone laboratory only',mapSha:hash(mapbuf),importedOperatorSha:hash(fs.readFileSync(path.join(mdl,'column.mjs'))),n:48,grid:1,yearSeconds:687*DAY,solSeconds:SOL,globalFiniteMinGasKgM2:minGas,maxOneStepResidualJm2:maxResidual,rows,snapshot};
fs.writeFileSync(path.join(dir,'spin.in-progress.json'),JSON.stringify(out,null,2)+'\n');fs.renameSync(path.join(dir,'spin.in-progress.json'),path.join(dir,'spin.json'));console.log(JSON.stringify(rows));

