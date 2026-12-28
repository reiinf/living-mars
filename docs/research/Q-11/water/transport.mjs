/* Q11: meridional tracer flux in an explicitly specified dry atmosphere.
 * kg in every belt, areas m², lats degrees S->N, Ls degrees and dt SECONDS.
 * Flux on each face is the only exchange between neighbouring cells.
 * Pa/dry pressure is a prescribed background, not changed by this tracer routine.
 * Equal gross dry-mass flow in the two directions of each face (no dry sources).
 */
export const R=3389500,G=3.71,L=2.834e6,AREA=4*Math.PI*R*R,DAY=86400;
const rad=Math.PI/180,sum=x=>x.reduce((a,b)=>a+b,0);
export const defaults={KAphelion:5e5,KPerihelion:2e6,Ueq:0,upperN:.15,upperS:.7,Pdry:636,safety:.35};
// Preserve the conditional Q10 source area and mass while respecting real ring areas.
// Uniform exposed fraction across the two northernmost 5° belts is a geometry
// hypothesis, not a reconstruction of the actual residual cap.
export function polarPatches(areas,inv){
 if(areas.length!==36)throw RangeError('polar patches require 36 five-degree belts');
 const sourceA=Array(36).fill(0),mass0=Array(36).fill(0),south=1,
   northArea=areas[34]+areas[35];
 if(!(inv.activeAreaM2[0]>=0&&inv.activeAreaM2[0]<=northArea&&inv.activeAreaM2[1]>=0&&inv.activeAreaM2[1]<=areas[south])
   ||inv.withdrawnSurfaceKg.some((m,i)=>!(Number.isFinite(m)&&m>=0)||(!inv.activeAreaM2[i]&&m>0)))throw RangeError('polar source exceeds belt capacity');
 sourceA[34]=inv.activeAreaM2[0]*areas[34]/northArea;
 sourceA[35]=inv.activeAreaM2[0]-sourceA[34];
 mass0[34]=inv.withdrawnSurfaceKg[0]*areas[34]/northArea;
 mass0[35]=inv.withdrawnSurfaceKg[0]-mass0[34];
 sourceA[south]=inv.activeAreaM2[1];mass0[south]=inv.withdrawnSurfaceKg[1];
 for(let i=0;i<36;i++)if(!(sourceA[i]>=0&&sourceA[i]<=areas[i]&&mass0[i]>=0))throw Error('invalid polar patch geometry');
 return {sourceA,mass0};
}
// Acceptance guard, not a root-finder: hot trial temperatures may be used for
// bracketing, but a surviving ice-bearing state at/above the triple point is invalid.
export function iceOnlyValid(T,iceMassKg){
 if(!Number.isFinite(T)||!(T>0)||!Number.isFinite(iceMassKg)||iceMassKg<0)throw RangeError('invalid phase state');
 return T<273.16||iceMassKg===0;
}
export function grid(n=36){return Array.from({length:n},(_,i)=>{const lo=-90+180*i/n,hi=lo+180/n;return {lo,hi,lat:(lo+hi)/2,w:(Math.sin(hi*rad)-Math.sin(lo*rad))/2};});}
export function transport(airMass,areas,lats,Ls,dt,cfg={}){
 const c={...defaults,...cfg},n=airMass.length,W=Float64Array.from(airMass), dry=typeof c.Pdry==='number'?Array(n).fill(c.Pdry):c.Pdry;
 if(n<2||areas.length!==n||lats.length!==n||dry.length!==n||!Number.isFinite(Ls)||!(dt>0&&Number.isFinite(dt))||[...W].some(x=>!Number.isFinite(x)||x<0)||Array.from(areas).some(x=>!(x>0&&Number.isFinite(x)))||Array.from(dry).some(x=>!(x>0&&Number.isFinite(x)))||[c.KAphelion,c.KPerihelion,c.Ueq].some(x=>!Number.isFinite(x)||x<0)||!(c.safety>0&&c.safety<=.5)||[c.upperN,c.upperS].some(x=>!(x>=0&&x<=1))||Array.from(lats).some((x,i)=>!Number.isFinite(x)||Math.abs(x)>=90||(i&&x<=lats[i-1])))throw RangeError('water transport inputs');
 // Obtain true boundary latitude from cumulative area; even unequal-width rings.
 if(Math.abs(sum(Array.from(areas))/AREA-1)>1e-8)throw Error('areas must tile sphere');
 const p=Math.sin(Ls*rad), season=.5-.5*p, K=c.KAphelion+(c.KPerihelion-c.KAphelion)*season,
   upper=c.upperN+(c.upperS-c.upperN)*season, denom=areas.map((a,i)=>a*dry[i]/G);
 const rates=[],out=new Float64Array(n);let acc=0,equator=-1;
 for(let i=0;i<n-1;i++){
   acc+=areas[i];const phi=Math.asin(Math.max(-1,Math.min(1,2*acc/AREA-1))),lat=phi/rad;
   if(Math.abs(lat)<1e-7)equator=i;
   const length=2*Math.PI*R*Math.cos(phi),C=2*(dry[i]/G)*(dry[i+1]/G)/((dry[i]+dry[i+1])/G),
    k=length*C*K/(R*(lats[i+1]-lats[i])*rad);
   // Upper branch is summer -> winter; return branch has exactly the same dry
   // mass flux. Effective velocity is a column-integrated proxy, not wind at height.
   // Equator-centred smooth circulation tapers out before polar belts. At equal
   // upper/lower mixing, counterflow becomes gradient flow, not uniform drift.
   const U=c.Ueq*Math.abs(p)*(p<0?1.5:1)*Math.pow(Math.cos(phi),2),
    adv=length*C*U, a=p>=0?2*(1-upper):2*upper, b=2-a,
    north=(k+a*adv)/denom[i],south=(k+b*adv)/denom[i+1];
   rates.push([north,south]);out[i]+=north;out[i+1]+=south;
 }
 let eqN=0,eqS=0,maxFlux=0;const faceKg=new Float64Array(n-1);
 // Positive explicit mixing scheme; dt adapts to largest summed outbound rate.
 // No clipping except validation: both sides of each flux share a single value.
 const m=Math.max(1,Math.ceil(dt*Math.max(...out)/c.safety));if(m>100000)throw RangeError('extreme transport substeps');
 const h=dt/m,delta=new Float64Array(n);
 for(let j=0;j<m;j++){
   delta.fill(0);for(let i=0;i<n-1;i++){const [a,b]=rates[i],f=(a*W[i]-b*W[i+1])*h;
     delta[i]-=f;delta[i+1]+=f;faceKg[i]+=f;maxFlux=Math.max(maxFlux,Math.abs(f/h));
     if(i===equator){if(f>0)eqN+=f;else eqS-=f;}
   }
   for(let i=0;i<n;i++){W[i]+=delta[i];if(W[i]<0)throw Error('negative vapor');}
 }
 return {airMass:W,faceKg,faceLatentJ:faceKg.map(f=>L*f),eqN,eqS,maxFlux,substeps:m,closureKg:sum(W)-sum(Array.from(airMass))};
}
// Shared energy authority can use this frozen-boundary monotone surface callback.
// sign dmH2O: +sublimation (ambient gains, surface cools), -condensation.
// Existing accessible ice and air are both finite. Conductance in m/s.
export function fluxH2O(T,{airKgM2,iceKgM2,exposedFraction=1,dryPa,dryMolarKg=.04334,airT=T,f=.8,exchangeVelocity=.006,dt}){
 if([airKgM2,iceKgM2,exchangeVelocity].some(x=>!(Number.isFinite(x)&&x>=0))||!(T>=90&&T<500&&dryPa>0&&dryMolarKg>0&&airT>0&&f>0&&f<=1&&dt>0&&exposedFraction>=0&&exposedFraction<=1))throw RangeError('surface exchange inputs');
 const Mw=.01801528,eps=Mw/dryMolarKg,Ta=Math.min(273.16,Math.max(110.00001,T)),
  pS=Math.exp(9.550426-5723.265/Ta+3.53068*Math.log(Ta)-.00728332*Ta),P=dryPa+G*airKgM2,
  q=airKgM2/(airKgM2+f*dryPa/G),rho=P/(8.314462618*airT*(q/Mw+(1-q)/dryMolarKg)),qs=Math.min(1,eps*pS/(P-(1-eps)*Math.min(pS,P)));
 return Math.max(-airKgM2,Math.min(iceKgM2,exchangeVelocity*rho*dt*exposedFraction*(qs-q)));
}
