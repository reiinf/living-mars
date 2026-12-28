/** Compare the delivered rapid hour/optical lookup against explicit instantaneous
 * Q15 vertical beam, terrain-free, at all 48x12 sampled points across chosen seasons. */
import fs from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {project,DAY,SOL,RAD,geometry,subSolar,dailySun,flux} from './radiation.mjs';import {readFixture} from './run.mjs';
const lib=r=>import(pathToFileURL(path.join(project,'docs/research',r)));
const {prepareColumn}=await lib('Q-15/energy/vertical.mjs'),{directionalSW}=await lib('Q-13/solar/solar.mjs'),{angularAlbedo}=await lib('Q-13/solar/surface.mjs');
export function check(days=[0,147,247,372,500,680],stride=1){
 const f=readFixture(),states=[[.30,0],[.17,0],[.17,1],[.17,100]],errs=[],toas=[],night=[],when=[],n=48;
 for(const day of days){const dec=geometry(day+.5,'modern').decl,ls=f.ls[day];for(const b of f.bands){const u=Math.sin(RAD*b.meta.lo),v=Math.sin(RAD*b.meta.hi),top=b.rows[day][5],light=subSolar(b.meta,ls,day,top,n),tau=dailySun(b.meta,ls,day,top).tau,layers=[{tauVis:tau/2,omega:.93,g:.65},{tauVis:tau/2,omega:.93,g:.65}],vertical=prepareColumn({layers}),angular=states.map(([a,m])=>angularAlbedo({bareAlbedo:a,frostAlbedo:.51,frostFraction:m/(1+m)}));
  const dots=[];let total=0;for(let s=0;s<n;s++)for(let lon=0;lon<12;lon++){const k=s*12+lon,cosH=-Math.cos(2*Math.PI*((day+(s+.5)/n)*DAY/SOL+(lon+.5)/12)),mu=[];for(let j=0;j<5;j++){const h=u+(j+.5)/5*(v-u);mu.push(Math.max(0,h*Math.sin(dec)+Math.sqrt(1-h*h)*Math.cos(dec)*cosH));}dots[k]=mu;total+=mu.reduce((a,x)=>a+x/5,0);}
  const scale=top*n*12/total;
  for(let k=0;k<dots.length;k+=stride){const l=dots[k],sum=l.reduce((a,x)=>a+x/5,0),q=8*k,look=light.q[q]+light.q[q+4];toas.push(Math.abs(scale*sum-look));if(sum===0)night.push(look);const refs=states.map(()=>0);
   for(const mu of l){if(mu===0)continue;const ray=mu<.01?opts=>directionalSW({layers,mu,...opts}):vertical.prepareRay(mu);for(let z=0;z<states.length;z++){refs[z]+=ray({S:scale*mu/5,...angular[z](mu)}).surfaceAbsorbed;}}
   for(let z=0;z<states.length;z++){errs.push(Math.abs(refs[z]-flux(light.q,q,light.op,...states[z])));}
  }when.push({day:day+1,ls,lat:b.meta.lat});
 }}
 const stats=v=>{v.sort((a,b)=>a-b);return{N:v.length,max:v.at(-1),p99:v[Math.floor(v.length*.99)],rms:Math.sqrt(v.reduce((a,x)=>a+x*x,0)/v.length)}};
 return{method:'Q15 direct ray adding/doubling at each of five latitude quadrature centers and all sampled raw physical local solar phases, horizon zero and original Q13 fallback; conditional reference. Absolute W/m².',samples:when,statesBareAandIceKgM2:states,absorbedSWErrorWm2:stats(errs),incidentTOAErrorWm2:stats(toas),nightTOASignalWm2:stats(night)};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url){const result=check();const out=path.join(path.dirname(fileURLToPath(import.meta.url)),'optical-check.json');fs.writeFileSync(out,JSON.stringify(result,null,2)+'\n');console.log(JSON.stringify({sw:result.absorbedSWErrorWm2,toa:result.incidentTOAErrorWm2,night:result.nightTOASignalWm2}));}
