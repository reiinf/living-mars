// Independent analog, multilayer HG Monte Carlo, one unit horizontal incident energy.
// Uses neither Q14's importance-weighted trajectory cache nor any candidate matrices.
import fs from 'node:fs';
import {fileURLToPath,pathToFileURL} from 'node:url';
import path from 'node:path';
import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url));
export const caseBytes=fs.readFileSync(path.join(here,'cases.json'));
export const cases=JSON.parse(caseBytes).cases;
const hash=b=>createHash('sha256').update(b).digest('hex');
const sum=a=>a.reduce((s,v)=>s+v,0);
function rng(seed) {
 let a=seed>>>0;
 if(a===0)a=0x9e3779b9;
 return ()=>{a^=a<<13;a^=a>>>17;a^=a<<5;return ((a>>>0)+.5)/4294967296;};
}
function check({mu,albedo,layers}) {
 if(!(mu>0&&mu<=1&&albedo>=0&&albedo<=1&&Array.isArray(layers)&&layers.length>0))throw Error('geometry');
 for(const {tauVis,omega,g} of layers)if(!(Number.isFinite(tauVis)&&tauVis>=0&&omega>=0&&omega<=1&&Math.abs(g)<1))throw Error('layer');
}
function scatteringCosine(g,u) {
 if(Math.abs(g)<1e-10)return 2*u-1;
 const r=(1-g*g)/(1-g+2*g*u);
 return Math.max(-1,Math.min(1,(1+g*g-r*r)/(2*g)));
}
export function walk(c,{photons=1000000,seed=c.seed}={}) {
 check(c);if(!Number.isInteger(photons)||photons<1)throw Error('photons');
 const {mu,albedo,layers}=c,A_d=c.albedoDirect??albedo,A_f=c.albedoDiffuse??albedo,random=rng(seed),n=layers.length; if(!(A_d>=0&&A_d<=1&&A_f>=0&&A_f<=1))throw Error('surface direct/diffuse albedo');
 const edges=[0];for(const l of layers)edges.push(edges.at(-1)+l.tauVis);
 const counts=Array(n+2).fill(0); // 0 ground, 1..n lower-to-upper, n+1 space
 let maxEvents=0,totalBounces=0,totalScatters=0;
 for(let p=0;p<photons;p++){
  let z=edges[n],i=n-1,d=-mu,j=0;
  let alive=true,direct=true;
  while(alive){
   if(++j>1000000)throw Error('photon safety limit hit, no truncation result');
   let ell=-Math.log(random());
   while(true){
    // Rising rays cross upper optical interfaces; falling rays cross lower.
    // The unused optical path is retained exactly, not resampled at the edge.
    const delta=d>0?edges[i+1]-z:z-edges[i];
    const crossing=d!==0?Math.max(0,delta)/Math.abs(d):Infinity;
    if(ell<crossing){
      z+=d*ell;
      const l=layers[i];
      if(random()>=l.omega){counts[i+1]++;alive=false;break;}
      const q=scatteringCosine(l.g,random()),a=2*Math.PI*random();
      d=Math.max(-1,Math.min(1,d*q+Math.sqrt(Math.max(0,(1-d*d)*(1-q*q)))*Math.cos(a)));
      totalScatters++;direct=false;break;
    }
    ell-=crossing;
    if(d>0){
      z=edges[i+1];i++;
      if(i===n){counts[n+1]++;alive=false;break;}
    }else{
      z=edges[i];i--;
      if(i<0){
        if(random()>=(direct?A_d:A_f)){counts[0]++;alive=false;break;}
        totalBounces++;direct=false;d=Math.sqrt(random());i=0;
        // A surface interaction changes direction; launch new exponential path.
        break;
      }
    }
   }
  }
  maxEvents=Math.max(maxEvents,j);
 }
 const fractions=counts.map(v=>v/photons);
 return {photons,seed,counts,fractions,stderr:fractions.map(v=>Math.sqrt(v*(1-v)/photons)),maxEvents,meanSurfaceBounces:totalBounces/photons,meanScatters:totalScatters/photons,residual:1-sum(fractions),absorbedOrder:['surface',...layers.map((l,i)=>'layer'+i),'space']};
}
// Analytic pure absorption (including Lambert diffuse reflected by surface).
// Diffuse escape over depth t is 2*E_3(t)=integral_0^1 2u exp(-t/u)du.
export function diffuseTransmission(t,n=8192){
 if(t===0)return 1;if(t<0||!Number.isFinite(t)||n%2)throw Error('bad optical depth');
 let s=2*Math.exp(-t);
 for(let i=1;i<n;i++){const u=i/n;s+=(i%2?4:2)*2*u*Math.exp(-t/u);}
 return s/(3*n);
}
export function pure(c){
 check(c);if(c.layers.some(l=>l.tauVis!==0&&l.omega!==0))throw Error('requires absorbing or vacuum layers');
 const n=c.layers.length,a=Array(n+2).fill(0),T=sum(c.layers.map(l=>l.tauVis));
 let down=1;
 for(let i=n-1;i>=0;i--){const next=down*Math.exp(-c.layers[i].tauVis/c.mu);a[i+1]=down-next;down=next;}
 const A=c.albedoDirect??c.albedo;a[0]=(1-A)*down;
 const reflected=A*down;let t=0,previous=1;
 for(let i=0;i<n;i++){t+=c.layers[i].tauVis;const next=diffuseTransmission(t);a[i+1]+=reflected*(previous-next);previous=next;}
 a[n+1]=reflected*diffuseTransmission(T);
 return {fractions:a,stderr:a.map(()=>0),residual:1-sum(a),absorbedOrder:['surface',...c.layers.map((l,i)=>'layer'+i),'space']};
}
export function reference({photons=1200000,convergencePhotons=2400000}={}){
 const rows=cases.map(c=>({id:c.id,kind:c.method,...(c.method==='exact'?pure(c):walk(c,{photons}))}));
 const convergence=['ordinary_dust_mixed','cloud_over_dust','thick_highly_forward_grazing','extreme_thick_hotspot'].map(id=>{
  const c=cases.find(x=>x.id===id),first=rows.find(x=>x.id===id),r=walk(c,{photons:convergencePhotons,seed:(c.seed^0xbadc0ffe)>>>0});
  return {id,...r,maxDifference:Math.max(...first.fractions.map((x,i)=>Math.abs(x-r.fractions[i]))),maxZ:Math.max(...first.fractions.map((x,i)=>Math.abs(x-r.fractions[i])/Math.max(1e-12,Math.hypot(first.stderr[i],r.stderr[i]))))};
 });
 return {source:'synthetic frozen geometry; fractions incident horizontal beam energy',caseSHA256:hash(caseBytes),photons,convergencePhotons,rows,convergence};
}
if(process.argv[1]&&pathToFileURL(path.resolve(process.argv[1])).href===import.meta.url)console.log(JSON.stringify(reference(),null,2));
