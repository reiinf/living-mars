// Independent directional-to-hemispheric closure: integrate actual photon
// peel-off radiance over outward directions, compare escaped photon weight.
// No observed normalization and never treat πI/μ0 at one view as hemispheric.
import fs from 'node:fs';import path from 'node:path';import {fileURLToPath,pathToFileURL} from 'node:url';import {createHash} from 'node:crypto';
const here=path.dirname(fileURLToPath(import.meta.url)),find=xs=>xs.find(fs.existsSync),p=find([path.join(here,'../optics/optics.mjs'),path.join(here,'../mars-q14-optics/optics.mjs')]),O=await import(pathToFileURL(p).href);
const hash=()=>createHash('sha256').update(fs.readFileSync(p)).digest('hex');
function gauss(n){let out=[];for(let i=0;i<Math.ceil(n/2);i++){let x=Math.cos(Math.PI*(i+.75)/(n+.5)),d=0;
 for(let k=0;k<20;k++){let a=1,b=0;for(let j=1;j<=n;j++){let v=((2*j-1)*x*a-(j-1)*b)/j;b=a;a=v;}d=n*(x*a-b)/(x*x-1);let q=x-a/d;if(Math.abs(q-x)<1e-15){x=q;break;}x=q;}
 let w=2/((1-x*x)*d*d);if(Math.abs(x)<1e-12)out.push([.5,w/2]);else out.push([(1-x)/2,w/2],[(1+x)/2,w/2]);}
 return out.sort((a,b)=>a[0]-b[0]);}
function test(label,{tau,incidence,A,omega,phase,shape=[0,0],photons=50000,n=12,naz=16}){
 const views=[],weights=[],mu0=Math.cos(incidence*Math.PI/180);
 for(const [mu,w]of gauss(n))for(let j=0;j<naz;j++){views.push({emission:Math.acos(mu)*180/Math.PI,relativeAzimuth:(j+.5)*180/naz});weights.push(2*mu*w/(naz*mu0));}
 const r=O.forward({tau,incidence,A,omega,phase,shape,photons,views,seed:92831});
 const radianceIntegral=r.if.reduce((z,x,j)=>z+x*weights[j],0);
 // Photon sampling budget residual exact; direction integration vs escaped estimator
 // independent MC sampling uncertainty (not observational error). Germane e→90 handled by GL.
 return {label,tau,incidence,A,omega,phase:phase.name,shape,photons,n,naz,escapeEstimator:r.reflect,integratedDirectionalRadiance:radianceIntegral,difference:Math.abs(radianceIntegral-r.reflect),budgetResidual:r.residual,truncated:r.truncated,minDirectional:Math.min(...r.if),pass:r.truncated<1e-8&&Math.abs(r.residual)<1e-10&&Math.abs(radianceIntegral-r.reflect)<.012};
}
const source=hash(),cases=[
 test('Lambert vacuum analytic',{tau:0,incidence:45,A:.23,omega:.93,phase:O.hgPhase(.65),photons:500,n:12}),
 test('non-Lambert reciprocal vacuum',{tau:0,incidence:75,A:.23,omega:.93,phase:O.hgPhase(.65),shape:[.7,.1],photons:500,n:12}),
 test('dust+ground actual full directional closure',{tau:.65,incidence:45,A:.23,omega:.93,phase:O.hgPhase(.65)}),
 test('side-phase dusty high-incidence closure',{tau:1.4,incidence:70,A:.30,omega:.93,phase:O.sidePhase({width:24,upper:false}),n:16,naz:16}),
 ];
if(hash()!==source)throw Error('source changed during run');console.log(JSON.stringify({reference:'Independent hemisphere Gauss-Legendre cos view plus azimuth quadrature. Integral (2/μ0) ∫ μ [mean azimuth πI/Fnormal] dμ, compare MC escaped weight. Includes 89°+ angles, never substitutes single view. .012 allowance for two MC estimators + quadrature.',sourceSHA:source,cases},null,2));
