// Physical CO₂ frost threshold and conditional *dry*, grey-column temperature diagnostic.
// Read-only. No Date.now, import, worker, world step, history sampling, or transfer.
// Source: Span & Wagner 1996 §3.4, doi:10.1063/1.555991.
export const YEAR=687, SIGMA=5.670374419e-8, S0=586.2;
const rad=Math.PI/180, TT=216.592, PT=5179.5;
const sin=Math.sin,cos=Math.cos, bound=(x,l,h)=>Math.max(l,Math.min(h,x));
export const weights=Object.freeze([sin(60*rad),(sin(75*rad)-sin(60*rad))/2,(1-sin(75*rad))/2,(sin(75*rad)-sin(60*rad))/2,(1-sin(75*rad))/2]);
export const names=Object.freeze(['low','N60–75','N75–90','S60–75','S75–90']);
const sinRanges=[[0,0],[sin(60*rad),sin(75*rad)],[sin(75*rad),1],[-sin(75*rad),-sin(60*rad)],[-1,-sin(75*rad)]];
const fixed=(x,min,max,id)=>{if(!Number.isFinite(x)||x<min||x>max)throw RangeError(id);return x;};
// Span & Wagner (1996) Eq. 3.12. Pa / 100 = mbar. Independent of other gases.
export function saturation(T){
  fixed(T,85,TT,'85 K .. triple point');
  const u=1-T/TT;
  return PT*Math.exp(TT/T*(-14.740846*u+2.4327015*u**1.9-5.3061778*u**2.9));
}
const pLo=saturation(85);
export function frost(p){
  if(!Number.isFinite(p)||p<pLo||p>PT)return null;
  let a=85,b=TT;
  for(let i=0;i<42;i++){const t=(a+b)/2;if(saturation(t)<p)a=t;else b=t;}
  return(a+b)/2;
}
export function geometry(day,mode='world'){
  fixed(day,0,1e8,'model day');
  if(!['world','eccentric'].includes(mode))throw RangeError('orbit mode');
  const phase=2*Math.PI*(day%YEAR)/YEAR,tilt=25.2*rad;
  if(mode==='world'){ // exact same deliberate seasonal declination as src/solar.js
    return {decl:tilt*sin(phase+Math.asin(12/25.2)),S:S0,orbitLongitude:null};
  }
  // Alternate orbit, not an ephemeris for the UTC launch date. Start +12° N rising.
  const e=.0934,lp=251*rad,ls0=Math.asin(sin(12*rad)/sin(tilt));
  const nu0=ls0-lp,E0=2*Math.atan2(Math.sqrt(1-e)*sin(nu0/2),Math.sqrt(1+e)*cos(nu0/2));
  const mean=E0-e*sin(E0)+phase;let E=mean;
  for(let i=0;i<7;i++)E-=(E-e*sin(E)-mean)/(1-e*cos(E));
  const nu=2*Math.atan2(Math.sqrt(1+e)*sin(E/2),Math.sqrt(1-e)*cos(E/2)),r=1-e*cos(E);
  return {decl:Math.asin(sin(tilt)*sin(nu+lp)),S:S0/(r*r),orbitLongitude:((nu+lp)/rad%360+360)%360};
}
const annualMean = new Map();
export function solar(day,mode='world',seasons=true){
  fixed(day,0,1e8,'model day');
  if(typeof seasons!=='boolean')throw TypeError('seasons');
  if(!seasons){
    // Isolate only time variability, not the regional mean flux. Fresh output arrays.
    if(!annualMean.has(mode)){
      const means=Array(5).fill(0);
      for(let j=0;j<YEAR;j++){const f=solar(j+.5,mode,true);
        for(let i=0;i<5;i++)means[i]+=f[i]/YEAR;}
      annualMean.set(mode,means);
    }
    return [...annualMean.get(mode)];
  }
  const {decl,S}=geometry(day,mode),f=[0];
  for(let i=1;i<5;i++){
    const [a,b]=sinRanges[i];let total=0;
    for(let j=0;j<20;j++){
      const u=a+(b-a)*((j+.5)/20),x=u*sin(decl),y=Math.sqrt(1-u*u)*cos(decl);
      const h=Math.acos(bound(-x/y,-1,1));
      total+=S/Math.PI*(h*x+y*sin(h));
    }
    f[i]=total/20;
  }
  f[0]=(S/4-f.reduce((v,s,i)=>v+weights[i]*s,0))/weights[0];
  return f;
}
export function opacityProxy(pp,highTau=.45){
  const curve=x=>.004*(100*x)**.4551,cap=curve(100);
  return pp<6?curve(6)*pp/6:pp<=100?curve(pp):cap+(highTau-cap)*bound((pp-100)/100,0,1);
}
// No latent heating: the question is whether a dry slab *could reach* the
// saturation line. With frost present its T would instead be partly pinned.
function dryK(sw,P,pp,referenceK,Dscale,tau200){
  const k=SIGMA/(1+.75*opacityProxy(pp,tau200)),D=.5*P*100*1.3e-4*Dscale;
  const target=.77*sw+D*referenceK;
  let a=0,b=650;
  for(let i=0;i<36;i++){const t=(a+b)/2;if(k*t**4+D*t<target)a=t;else b=t;}
  return(a+b)/2;
}
/**
 * Accepts exactly one selected public createWorld.sample() or a plain object:
 * {pCO2Mbar, pressureMbar, meanTemperatureK, modelDay}. With only pCO2Mbar
 * true threshold only. Missing data are not interpreted as zero or as frost.
 * The 4 regional rows are fast sensitivity snapshots, NOT trajectories or a
 * numeric bound on real surface temperature. No phase/flux is diagnosed.
 */
export function polarFrostDiagnostic(snapshot){
  const s=snapshot??{},a=s.atmosphere?.diagnostics;
  const pp=s.pCO2Mbar??a?.species?.co2?.partialMbar, P=s.pressureMbar??a?.pressureMbar??s.pressure;
  const ref=s.meanTemperatureK??(Number.isFinite(s.temp)?s.temp+273.15:null),day=s.modelDay??s.age??s.day;
  const tf=frost(pp),base={status:'unavailable',pCO2Mbar:Number.isFinite(pp)?pp:null,frostK:tf,
    bands:[],massKg:null,affectsWorld:false};
  if(tf===null)return {...base,reason:pp===0?'no-atmospheric-co2':'missing-or-outside-solid-curve'};
  if(![P,ref,day].every(Number.isFinite)||day<0||day>1e8||P+1e-10<pp||P>300||pp<1||pp>200||ref<100||ref>330){
    return {...base,status:'threshold-only',reason:'local-energy-input-missing-or-outside-envelope'};
  }
  const fluxes=solar(day,'world'),hemisphere=['','north','north','south','south'];
  const bands=fluxes.slice(1).map((sw,j)=>{
    const i=j+1,T=[];
    for(const D of [.35,1,1.8])for(const tau of [.265,.45,.8])T.push(dryK(sw,P,pp,ref,D,tau));
    const minK=Math.min(...T),maxK=Math.max(...T);
    return {id:['','north-60-75','north-75-90','south-60-75','south-75-90'][i],hemisphere:hemisphere[i],
      label:names[i],minK,maxK,nominalK:dryK(sw,P,pp,ref,1,.45),
      relation:maxK<tf?'all-cold':minK>tf?'all-warm':'mixed'};
  });
  return {...base,status:'ok',bands,modelDay:day,method:'conditional-dry-seasonal-envelope-v1'};
}
