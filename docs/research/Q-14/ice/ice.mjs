/* Q14 finite granular ice layer, geometry separate from optical opacity. */
import fs from 'node:fs';
import {createHash} from 'node:crypto';
const raw=fs.readFileSync(new URL('inputs/mie.csv',import.meta.url));
export const dataSha=createHash('sha256').update(raw).digest('hex');
const grid=new Map();
for(const l of raw.toString().trim().split(/\r?\n/)){
 const [id,r,um,Q,A,g]=l.split(',').map(Number),k=(id?'h2o':'co2')+'-'+r;
 if(!grid.has(k))grid.set(k,[]);grid.get(k).push({um,Q,A,g});
}
const rho={h2o:917,co2:1560},solarC2=14387.76877,rad=Math.PI/180;
const sunB=w=>w**-5/Math.expm1(solarC2/(w*5772)),
 norm=grid.values().next().value.reduce((a,b)=>a+sunB(b.um),0);
const dust={Q:2.5,A:2.5*(1-.92),g:.75,r:1.5e-6,rho:2500}; // HW 2004 atmospheric dust proxy, not measured surface dust
export const bands=[
 {lo:60,hi:65,N:{Atoa:.4,eps32:.92,epsBol:.92},S:{Atoa:.41,eps32:.93,epsBol:.93}},
 {lo:65,hi:70,N:{Atoa:.4,eps32:.87,epsBol:.89},S:{Atoa:.47,eps32:.9,epsBol:.91}},
 {lo:70,hi:75,N:{Atoa:.38,eps32:.83,epsBol:.86},S:{Atoa:.51,eps32:.88,epsBol:.89}},
 {lo:75,hi:80,N:{Atoa:.39,eps32:.82,epsBol:.86},S:{Atoa:.56,eps32:.85,epsBol:.87}},
 {lo:80,hi:87,N:{Atoa:.4,eps32:.75,epsBol:.83},S:{Atoa:.59,eps32:.81,epsBol:.85}}
]; // Gary-Bicas (2020) Table1
export const regional={N:{Atoa:.39,dustTau:.30,waterTau:.11,eps32:.84,epsBol:.87,qdust:1e-5},
 S:{Atoa:.51,dustTau:.46,waterTau:.12,eps32:.87,epsBol:.89,qdust:1e-6}};
function rates(Q,A,g,r,R){const scale=3/(4*R*r);return {ext:Q*scale,sca:(Q-A)*scale,back:(Q-A)*scale*(1-g)};}
export function massOpacity(id,r,qd=0){
 const a=grid.get(id+'-'+r);if(!a||!(Number.isFinite(qd)&&qd>=0&&qd<=1))throw RangeError('optics or dust mass fraction');
 const D=rates(dust.Q,dust.A,dust.g,dust.r,dust.rho);
 return a.map(b=>{const I=rates(b.Q,b.A,b.g,r*1e-6,rho[id]);
  // Dust is an explicitly present conditional fraction of the finite layer mass.
  const ext=I.ext*(1-qd)+D.ext*qd,sca=I.sca*(1-qd)+D.sca*qd,back=I.back*(1-qd)+D.back*qd;
  return {um:b.um,ext,sca,back,abs:ext-sca,tr:ext-sca+back};});
}
export function broadbandOpacity(id,r,qd=0){
 const p=massOpacity(id,r,qd),z={ext:0,abs:0,tr:0,back:0};
 for(const c of p){const w=sunB(c.um)/norm;for(const k of Object.keys(z))z[k]+=w*c[k];}
 return z;
}
export function layerRT(tau,w,g,mu){
 if(!(tau>=0&&w>=0&&w<=1&&g>=-1&&g<=1&&mu>0&&mu<=1))throw RangeError('RT inputs');
 const a=1-w*(1+g)/2,b=w*(1-g)/2,k=Math.sqrt(Math.max(0,(a-b)*(a+b))),d=tau/mu;
 if(k<1e-14){const den=1+a*d;return {r:b*d/den,t:1/den};}
 const x=k*d,e=Math.exp(-2*x),den=(1+e)+(a/k)*(-Math.expm1(-2*x));return {r:(b/k)*(-Math.expm1(-2*x))/den,t:2*Math.exp(-x)/den};
}
const fraction=x=>Number.isFinite(x)&&x>=0&&x<=1;
export function rollup({id='co2',r=1000,meanKg,fGeo=1,qd=0,bare=.23,mu=.5,SW=100}){
 if(!(Number.isFinite(meanKg)&&meanKg>=0&&fraction(fGeo)&&fraction(bare)&&Number.isFinite(SW)&&SW>=0)||(!fGeo&&meanKg))throw RangeError('finite geometry/mass inputs');
 const onCovered=fGeo?meanKg/fGeo:0;
 let refl=0,under=0,iceAbs=0;
 for(const p of massOpacity(id,r,qd)){const omega=p.sca/p.ext,g=1-p.back/p.sca,{r,t}=layerRT(p.ext*onCovered,omega,g,mu),a=1-r-t;
   const down=t/(1-r*bare),R=r+t*bare*down;
   const w=sunB(p.um)/norm;refl+=w*(fGeo*R+(1-fGeo)*bare);under+=w*(fGeo*down*(1-bare)+(1-fGeo)*(1-bare));iceAbs+=w*fGeo*a*(1+bare*down);
 }
 return {surfaceAlbedo:refl,groundAbsWm2:SW*under,iceAbsWm2:SW*iceAbs,reflectedWm2:SW*refl,energyClosureWm2:SW*(1-refl-under-iceAbs),fGeo,meanKg,onCoveredKgM2:onCovered,dustKgM2:meanKg*qd,iceKgM2:meanKg*(1-qd)};
}
export function apparentAtmosphere(A,{dustTau,waterTau,mu}){
 if(!fraction(A))throw RangeError('A');
 const tau=dustTau+waterTau,sc=dustTau*.92+waterTau*.98,g=sc?(dustTau*.92*.75+waterTau*.98*.8)/sc:0;
 const {r,t}=layerRT(tau,tau?sc/tau:0,g,mu);
 return {r,t,Atoa:r+t*t*A/(1-r*A),downFrac:t/(1-r*A)};
}
export function inferSurface(Atoa,params){
 if(!fraction(Atoa))throw RangeError('TOA');
 const {r,t}=apparentAtmosphere(0,params),A=(Atoa-r)/(t*t+r*(Atoa-r));
 return fraction(A)?A:null;
}
// Direct handoff: optical weight is NOT geometrical frost fraction.
const opacityCache=new Map();
export function surfaceOptics({lat,CO2iceKgM2,bareAlbedo,frostAlbedo,iceEmissivity},{kind='iceBands',r=1000,fGeo=null}={}){
 if(!(Number.isFinite(lat)&&Math.abs(lat)<=90&&CO2iceKgM2>=0&&Number.isFinite(CO2iceKgM2)&&fraction(bareAlbedo)&&fraction(frostAlbedo)&&fraction(iceEmissivity)))throw RangeError('surface state');
 // Do not extrapolate MCS regional observation below 60°.
 const old=CO2iceKgM2/(CO2iceKgM2+1);
 if(Math.abs(lat)<60)return {bareAlbedo,frostAlbedo,iceEmissivity,frostFraction:old,lwFrostFraction:old};
 const hem=lat>=0?'N':'S',a=regional[hem],b=bands.find(x=>Math.abs(lat)<x.hi)??bands.at(-1),correct=inferSurface(a.Atoa,{...a,mu:.5});
 let f=old;
 if(kind==='thinUniform'||kind==='thinPatch'){
   const k=r+'-'+a.qdust;if(!opacityCache.has(k))opacityCache.set(k,broadbandOpacity('co2',r,a.qdust).tr);
   const area=fGeo??(kind==='thinUniform'?1:Math.min(1,CO2iceKgM2/(910*1.5)));
   if(!(fraction(area)&&(area>0||CO2iceKgM2===0)))throw RangeError('patch geometry');
   f=CO2iceKgM2&&area?area*(-Math.expm1(-opacityCache.get(k)*CO2iceKgM2/area)):0;
 }
 return {bareAlbedo,frostAlbedo:correct??frostAlbedo,iceEmissivity:b[hem].epsBol,frostFraction:f,lwFrostFraction:old};
}
export function veneer({h2oMassKgM2,co2MassKgM2,solidFraction=.5,thickness=.0002,embeddedWaterFraction=.0019,retained=1}){
 if([h2oMassKgM2,co2MassKgM2,thickness].some(x=>!(Number.isFinite(x)&&x>=0))||!(solidFraction>0&&solidFraction<=1&&fraction(embeddedWaterFraction)&&fraction(retained)))throw RangeError('veneer input');
 const required=rho.h2o*solidFraction*thickness,fromExistingIce=co2MassKgM2*embeddedWaterFraction*retained;
 return {requiredKgM2:required,externalWaterUsedKgM2:0,
 availableKgM2:h2oMassKgM2+fromExistingIce,maxOpticallyVeneeredFraction:required?Math.min(1,(h2oMassKgM2+fromExistingIce)/required):0,
 necessarySublimatedCO2KgM2:embeddedWaterFraction*retained?Math.max(0,required-h2oMassKgM2)/(embeddedWaterFraction*retained):null};
}
