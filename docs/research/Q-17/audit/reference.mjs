import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath,pathToFileURL } from 'node:url';
import { createHash } from 'node:crypto';
import { gzipSync } from 'node:zlib';
const here=path.dirname(fileURLToPath(import.meta.url));
export const sha=b=>createHash('sha256').update(b).digest('hex');
export const expectedSHA='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0';
export const project=[process.env.MARS_Q17_ROOT,process.env.MARS_Q16_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q16')].filter(Boolean).map(p=>path.resolve(p)).find(p=>fs.existsSync(path.join(p,'docs/research/Q-16/audit/observations.json')));
if(!project)throw Error('Missing published Q16 tree; set MARS_Q17_ROOT');
export const R=3389500,Rg=3396000,G=3.71,M=6.4171e23,A=4*Math.PI*R*R,BARS=A*100/G;
const rad=Math.PI/180;
const weight=(lo,hi)=>(Math.sin(hi*rad)-Math.sin(lo*rad))/2;
export const lat=[-57.5,-52.5]; export const ws=lat.map(v=>weight(v-2.5,v+2.5));export const W=ws.reduce((a,b)=>a+b);
const J=u=>5*u**4/8-3*u*u/4;
export const kc=Array.from({length:36},(_,i)=>(J(Math.sin((-85+i*5)*rad))-J(Math.sin((-90+i*5)*rad)))*A/2*(R/Rg)**3/M/Math.sqrt(7)*1e9);
// Unlike Q16 diagnostic, archive only 7 scalars/day; assembled before candidate outcomes.
export function extract(file){
 const raw=fs.readFileSync(file),digest=sha(raw);if(digest!==expectedSHA)throw Error('Not exact original Q15 CSV');
 const [header,...lines]=raw.toString().trim().split(/\r?\n/);const hdr=header.split(',');let cols=[];for(let i=0;i<36;i++){const ix=hdr.indexOf('CO2iceKgM2_'+(-90+i*5)+'_'+(-85+i*5));if(ix<0)throw Error('Wrong column');cols.push(ix);}
 const rows=lines.map((s,i)=>{const a=s.split(',').map(Number),ice=cols.map(j=>a[j]);if(i+1!==a[0]||a.length!==147||ice.some(v=>!Number.isFinite(v)||v<0))throw Error('Invalid original row');
 return [a[0],a[1],a[2],ice[6],ice[7],ice.slice(0,6).reduce((z,x,j)=>z+x*A*weight(-90+5*j,-85+5*j),0)/1e15,ice.reduce((z,x,j)=>z+x*kc[j],0)];});
 if(rows.length!==687)throw Error('Incomplete year');
 return {csvSHA256:digest,columns:['modelEarthDayEnd','midStepLsDeg','dryP_mbar','S55to60kgm2','S50to55kgm2','interiorS60to90_E15kg','wholeFrostC30_times1e9'],rows};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){
 const f=process.argv[2]||process.env.Q15_CSV||path.join(project,'docs/research/Q-15/carbon/verticalSW.csv');
 const out=JSON.stringify(extract(f))+'\n';
 process.stdout.write(gzipSync(Buffer.from(out),{level:9}));
}
