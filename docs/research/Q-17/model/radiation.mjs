import fs from 'node:fs'; import {createHash} from 'node:crypto'; import path from 'node:path'; import {fileURLToPath,pathToFileURL} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url));
export const project=[process.env.MARS_Q17_ROOT,path.resolve(here,'../../../..'),path.resolve(here,'../mars-live-q16')].filter(Boolean).find(p=>fs.existsSync(path.join(p,'docs/research/Q-16/carbon/replay.json')));
if(!project)throw Error('Set MARS_Q17_ROOT to the checked-out Q16 baseline');
const pinnedQ15={
 "Q-11/carbon/twolayer.mjs": "b41b90cb21e3193764618fa56865d371ecaa020c8bbce9bcfeb005d1ea458024",
 "Q-12/carbon/observed-optics.mjs": "7ff7e3211497ccc527bc9709d2168afb58d521e84f329f078b06c8fc9f5d69ae",
 "Q-12/dust/observed-dust.json": "d45902d5f8391978fcd8b31c2951d3a258e92ef17ef987e2e6379883e72ad70e",
 "Q-13/solar/surface.mjs": "61e101c0b8a08533e03ba7706ca090fa14c32268062970654ffa89f7d903c567",
 "Q-13/solar/solar.mjs": "6da643d961f5783775808f15bc54667fbca55f9cb4b23e707bf4108ce8b5c641",
 "Q-15/energy/vertical.mjs": "54f77fdff515408b318d1ea8b6bd606c8137f3ec7c35546f6fd5e4d01eba429b"
};
for(const [rel,expected] of Object.entries(pinnedQ15)){const bytes=fs.readFileSync(path.join(project,'docs/research',rel));if(createHash('sha256').update(bytes).digest('hex')!==expected)throw Error('Q17 baseline file changed: '+rel);}
const repo=rel=>import(pathToFileURL(path.join(project,'docs/research/',rel)));
const {prepareGeometry,directionalSW}=await repo('Q-13/solar/solar.mjs');
const {prepareColumn}=await repo('Q-15/energy/vertical.mjs');
const {regolithRatio,diffuseRatio}=await repo('Q-13/solar/surface.mjs');
const {observedOptics}=await repo('Q-12/carbon/observed-optics.mjs');
export const {geometry,tf,L,G,DAY,CP,TR,SIG}=await repo('Q-11/carbon/twolayer.mjs');export const AREA=4*Math.PI*3389500**2, SOL=88775, RAD=Math.PI/180;
const obs=observedOptics().fn;
// Each black-ground response separates direct beam, diffuse, directional-regolith beam moment.
// r=Lambert lower-boundary return per upward W: independent of illumination/zenith for fixed vertical optics.
// Q13 near-horizon fallback is a different diffuse operator, thus separate terms, never mix return factors.
let cachedTau=null,optical=null;
function setup(tau){
 if(tau===cachedTau)return optical;
 const layers=[0,1].map(()=>({tauVis:tau/2,omega:.93,g:.65})),col=prepareColumn({layers});
 const r=col.ground[1];const zz=directionalSW({layers,S:1,mu:.005,albedo:0}),xx=directionalSW({layers,S:1,mu:.005,albedo:1});
 // With a white ground all incident ground irradiance rises; diffuse drops include the returned flux.
 const r0=xx.diffuseAtGround+xx.directAtGround>0?(xx.diffuseAtGround-zz.diffuseAtGround)/(xx.diffuseAtGround+xx.directAtGround):0;
 const Bmu=mu=>{if(mu===0)return [0,0];if(mu<.01){const z=directionalSW({layers,S:1,mu,albedo:0});return [z.directAtGround,z.diffuseAtGround];}let X=col.coefficients(mu);return [X[0],X[1]];};
 const K=128,table=new Float64Array(2*(K+1)),below=new Float64Array(18);
 for(let i=0;i<=K;i++){const a=Bmu(.01+.99*i/K);table.set(a,2*i);}
 // Lower branch has a finite limiting diffuse fraction as mu->0+, but the incident contribution vanishes.
 for(let i=0;i<=8;i++){const a=Bmu(Math.max(1e-8,Math.min(.01-1e-10,i*.01/8)));below.set(a,2*i);}
 function approx(mu,exact=false){if(exact)return Bmu(mu);
  let low=mu<.01,arr=low?below:table,n=low?8:K,x=low?mu/.01*n:(mu-.01)/.99*n,i=Math.min(n-1,Math.max(0,Math.floor(x))),f=x-i;
  return [arr[2*i]+(arr[2*i+2]-arr[2*i])*f,arr[2*i+1]+(arr[2*i+3]-arr[2*i+1])*f];
 }
 cachedTau=tau;optical={r,r0,approx};return optical;
}
function accumulate(out,o,mu,w,opt,exact=false){if(mu<=0)return;const [b,d]=opt.approx(mu,exact),k=mu<.01?o+4:o;out[k]+=w*mu;out[k+1]+=w*mu*b;out[k+2]+=w*mu*b*regolithRatio(mu);out[k+3]+=w*mu*d;}
export function flux(v,i,op,ab,m) {
 const f=m/(m+1),af=ab*diffuseRatio*(1-f)+.51*f;
 let q=0;for(let a=0;a<2;a++){const k=i+a*4,r=a?op.r0:op.r,b=v[k+1],adB=ab*(1-f)*v[k+2]+.51*f*b,d=v[k+3];q+=b-adB+(1-af)*(d+r*adB)/(1-r*af);}
 return q;
}
export function dailySun(band,ls,day,top){
 const u=Math.sin(band.lo*RAD),v=Math.sin(band.hi*RAD),g=geometry(day+.5,'modern'),tau=obs({ls,lat:band.lat}).dust.vis,opt=setup(tau),q=new Float64Array(8);
 if(Math.abs(ls-g.ls)>1e-8)throw Error('season anchor');
 for(const z of prepareGeometry({u,v},g.decl))accumulate(q,0,z.mu,z.weight,opt,true);
 const scale=top/(q[0]+q[4]);for(let k=0;k<8;k++)q[k]*=scale;
 return {q,op:{r:opt.r,r0:opt.r0},tau};
}
export function subSolar(band,ls,day,top,n,phaseH=0,hardNight=false){
 const sd=geometry(day+.5,'modern').decl,u=Math.sin(band.lo*RAD),v=Math.sin(band.hi*RAD),tau=obs({ls,lat:band.lat}).dust.vis,opt=setup(tau);
 // Tabulate 256 equally spaced hour angles in [0,pi], five area-weighted latitude points.
 // Linear interpolation is in flux moments, not in regolith response or a fixed albedo.
 const H=256,tab=new Float64Array((H+1)*8);for(let i=0;i<=H;i++){const cosH=Math.cos(i*Math.PI/H);for(let j=0;j<5;j++){const z=u+(j+.5)/5*(v-u),mu=z*Math.sin(sd)+Math.sqrt(1-z*z)*Math.cos(sd)*cosH;accumulate(tab,8*i,mu,1/5,opt);}}
 const q=new Float64Array(n*12*8),horizon=Array.from({length:5},(_,j)=>{const a=u+(j+.5)/5*(v-u);return -a*Math.sin(sd)/(Math.sqrt(1-a*a)*Math.cos(sd));});let I=0;
 for(let s=0;s<n;s++)for(let lon=0;lon<12;lon++){
  const t=(day+(s+.5)/n)*DAY/SOL+(lon+.5)/12+phaseH/24; // t local solar days; zero local midnight at 0 E
  let x=2*Math.abs(t-Math.floor(t)-.5)*H;let j=Math.min(H-1,Math.floor(x)),f=x-j,k=8*(s*12+lon);
  if(hardNight&&Math.cos(x*Math.PI/H)<=Math.min(...horizon))continue;
  for(let m=0;m<8;m++)q[k+m]=tab[8*j+m]+f*(tab[8*(j+1)+m]-tab[8*j+m]);I+=q[k]+q[k+4];
 }
 const scale=top*n*12/I;for(let k=0;k<q.length;k++)q[k]*=scale;return{q,op:{r:opt.r,r0:opt.r0},scaleNormal:scale};
}
