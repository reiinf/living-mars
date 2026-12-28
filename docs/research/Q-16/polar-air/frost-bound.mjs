// Deliberately non-evolving diagnostics. Mass-weight vs mole fraction,
// energy is transferred between air and surface, not added.
export const G=3.71,CP=735,DAY=86400,L=590000,SIG=5.670374419e-8,A=4*Math.PI*3389500**2,MC=44.0095,REFNC=.043;
const R=8.314462618;
export const mol={co2:MC,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
const sum=x=>x.reduce((a,b)=>a+b,0);
export const xFromMass=(w,mNC)=>w*MC/(w*MC+(1-w)*mNC);
export const massFromX=(x,mNC)=>x*mNC/(x*mNC+(1-x)*MC);
export const ncMolarMass=q=>sum(Object.values(q))/sum(Object.entries(q).map(([k,v])=>v/mol[k]));
export const twilight=(lat,ls)=>Math.asin(Math.sin(25.2*Math.PI/180)*Math.sin(ls*Math.PI/180))*180/Math.PI;
export const polarNight=(lat,ls)=>lat*twilight(lat,ls)<0&&Math.abs(lat)>90-Math.abs(twilight(lat,ls));
// Full zonal band condition stronger than center; no SW artificially removed.
export const darkBand=(band,ls)=>polarNight(band.lo,ls)&&polarNight(band.hi,ls);
export const pFraction=h=>1-Math.exp(-h/11); // source crude isothermal 11 km scale height; h in km
export const tfPa=p=>3182.48/(27.9546-Math.log(p)); // Piqueux 2023 James relation; domain modern Mars only.
export const flux=(H,Tg,Ta)=>{if(!(Number.isFinite(H)&&H>=0&&Tg>0&&Ta>0))throw Error('invalid exchange');const v=H*(Tg-Ta);return{surface:-v,air:v};};
// neutral bulk estimate (NOT identified for pressure-half temperatures).
export function neutralH({pPa,T,xNC,mNC,U,z=1.6,z0=.01,cp=CP}) {
 if(!(pPa>0&&T>0&&xNC>=0&&xNC<=1&&U>=0&&z>z0&&z0>0))throw RangeError('neutral bulk input');
 const M=(xNC*mNC+(1-xNC)*MC)/1000,rho=pPa*M/(R*T),Cd=.4**2/Math.log(z/z0)**2;
 return rho*cp*Cd*U;
}
// Every band has fixed column mass fraction w*pFactor. A specified enriched
// basal fraction in dark bands uses measured-reference xNC=EF*0.043, not
// multiplicative amplification of global model x (which is seasonal).
// Uniform other air gets a compensating mole fraction so total NC/CO2 exact.
// No scenario can consume more NC than exists: return unsupported not clip.
export function allocate({PdryMbar,ncMbar,mNC,bands,ls,ice,scenario}) {
 if(!(PdryMbar>ncMbar&&ncMbar>0&&mNC>0&&bands.length===ice.length))throw Error('bad mass state');
 const totalMass=sum(bands.map(b=>b.w*b.pFactor));if(Math.abs(totalMass-1)>1e-8)throw Error('column mass normalization');
 if(![0,6,8].includes(scenario?.northEF)||![0,6,7].includes(scenario?.southEF)||!(scenario.northKm>=0&&scenario.northKm<=2))throw Error('outside declared scenarios');
 const baselineW=ncMbar/PdryMbar,xGlobal=xFromMass(baselineW,mNC);
 const specified=bands.map((b,i)=>{
  const north=b.lat>0,e=north?scenario.northEF:scenario.southEF;
  return {fraction:e>0&&darkBand(b,ls)&&ice[i]>1e-6?(north?pFraction(scenario.northKm):1):0,x:e*REFNC};
 });
 const targetMass=sum(specified.map((s,i)=>s.fraction*bands[i].w*bands[i].pFactor*massFromX(s.x,mNC)));
 const targetFraction=sum(specified.map((s,i)=>s.fraction*bands[i].w*bands[i].pFactor));
 if(targetMass>baselineW+1e-12||baselineW-targetMass>1-targetFraction+1e-12)return {known:false,reason:'finite NC inventory cannot support assigned conditional scenario',targetNCGlobalMassFraction:targetMass,availableNCGlobalMassFraction:baselineW};
 const bgW=(baselineW-targetMass)/(1-targetFraction),bgX=xFromMass(bgW,mNC);
 const rows=specified.map((s,i)=>{
  const b=bands[i],x=s.fraction?s.x:bgX,pLocal=PdryMbar*100*b.pFactor;
  const ncW=s.fraction*massFromX(s.x,mNC)+(1-s.fraction)*bgW;
  return {fraction:s.fraction,specifiedX:s.fraction?s.x:null,surfaceX:x,backgroundX:bgX,columnNCMassFraction:ncW,pCO2Pa:pLocal*(1-x),pCO2BaselinePa:pLocal*(1-xGlobal),pLocalPa:pLocal,baselineX:xGlobal};
 });
 const residual=sum(rows.map((s,i)=>s.columnNCMassFraction*bands[i].w*bands[i].pFactor))*PdryMbar-ncMbar;
 if(Math.abs(residual)>1e-10)throw Error('NC budget residual');
 return {known:true,rows,residualMbar:residual,CO2residualMbar:-residual,backgroundX:bgX,globalX:xGlobal,targetMassFraction:targetMass,targetColumnMassFraction:targetFraction};
}
