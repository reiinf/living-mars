/* Q10 / finite atmospheric H2O, standalone research model. No live imports, clock,
   DOM, network, random numbers or writes. All internal masses kg, energies J,
   areas m2, rates SI. Working reservoirs deliberately exclude deep ice and the
   8+24+2 kg in independent canonical columns. See README for limits/sources. */
export const C=Object.freeze({r:3389500,g:3.71,day:86400,year:687,R:8.314462618,
  sigma:5.670374419e-8,eps:.95,ice:917,L:2.834e6,Mw:.01801528,Md:.04334,
  sun:586.2,e:.0934,tilt:25.19,peri:251,na:596893e6,sa:24000e6,
  sc:103642e6,nVol:.821e15,sVol:1.6e15});
export const AREA=4*Math.PI*C.r**2;
const rad=Math.PI/180,clamp=(x,l,h)=>Math.max(l,Math.min(h,x)), sum=a=>a.reduce((x,y)=>x+y,0);
const p=(x,n)=>Number.isFinite(x)&&x>=0?x:(()=>{throw RangeError(n)})();
export const defaults=Object.freeze({depthM:.01,airPrUm:10,windExchange:.006,
  mixDays:35,exposureN:1,exposureS:.5,southTrap:true, deepWaterVolFractionN:.95,
  deepWaterVolFractionS:.85, boundaryFraction:.8, surfaceCapacity:1.6e6,
  transport:true,exchange:true,solar:true,modernDryPa:636});
export function polarInventory(opt={}){
 const o={...defaults,...opt};
 if([o.deepWaterVolFractionN,o.deepWaterVolFractionS,o.exposureN,o.exposureS].some(x=>!(x>=0&&x<=1)) || !(o.depthM>=0&&o.depthM<=1&&Number.isFinite(o.depthM)))throw RangeError('inventory');
 const surfaces=[C.na*o.exposureN,C.sa*o.exposureS],radar=[C.nVol*o.deepWaterVolFractionN*C.ice,C.sVol*o.deepWaterVolFractionS*C.ice];
 const mobile=surfaces.map(a=>a*o.depthM*C.ice);
 return {bulkIceKg:radar,withdrawnSurfaceKg:mobile,untouchedKg:radar.map((v,i)=>v-mobile[i]),activeAreaM2:surfaces};
}
export function saturationPa(T){ // Murphy & Koop 2005, eq. 7; used solely for ice.
 if(!(T>110&&T<=273.16))throw RangeError('ice saturation validity');
 return Math.exp(9.550426-5723.265/T+3.53068*Math.log(T)-.00728332*T);
}
export function airDiagnostic(W,Pdry,Mdry=C.Md,f=1){
 if(!(Pdry>0&&Mdry>0&&f>0&&f<=1&&W>=0&&Number.isFinite(W)))throw RangeError('air inputs');
 const D=Pdry/C.g,P=Pdry+W*C.g,x=(W/C.Mw)/(W/C.Mw+f*D/Mdry),q=W/(W+f*D);
 return {P,weightPa:W*C.g,partialPa:x*P,q,meanMolarKg:(q/C.Mw+(1-q)/Mdry)**-1};
}
function keplerMean(ls){const v=(ls-C.peri)*rad,E=2*Math.atan2(Math.sqrt(1-C.e)*Math.sin(v/2),Math.sqrt(1+C.e)*Math.cos(v/2));return E-C.e*Math.sin(E);}
export function orbit(day=0,ls0=0){
 const M=keplerMean(ls0)+2*Math.PI*day/C.year; let E=M;
 for(let k=0;k<6;k++)E-=(E-C.e*Math.sin(E)-M)/(1-C.e*Math.cos(E));
 const ls=((2*Math.atan2(Math.sqrt(1+C.e)*Math.sin(E/2),Math.sqrt(1-C.e)*Math.cos(E/2))/rad+C.peri)%360+360)%360;
 return {ls,sd:Math.asin(Math.sin(C.tilt*rad)*Math.sin(ls*rad)),solar:C.sun/(1-C.e*Math.cos(E))**2};
}
function insolation(lat,o){
 const x=lat*rad,h=Math.acos(clamp(-Math.tan(x)*Math.tan(o.sd),-1,1));
 return Math.max(0,o.solar/Math.PI*(h*Math.sin(x)*Math.sin(o.sd)+Math.cos(x)*Math.cos(o.sd)*Math.sin(h)));
}
export function genesis(opt={}){
 const o={...defaults,...opt}, inv=polarInventory(o);
 if(!(o.surfaceCapacity>0&&o.windExchange>=0&&o.mixDays>0&&o.boundaryFraction>0&&o.boundaryFraction<=1))throw RangeError('parameters');
 const edges=[-90,-70,-40,0,40,70,90];
 const cells=edges.slice(0,-1).map((lo,i)=>{
   const m=(Math.sin(lo*rad)+Math.sin(edges[i+1]*rad))/2,lat=Math.asin(m)/rad;
   const a=AREA/2*(Math.sin(edges[i+1]*rad)-Math.sin(lo*rad));
   const parts=[];function surface(kind,A,latitude,mass,albedo){
     if(A>0)parts.push({kind,A,lat:latitude,mass,albedo,T:210-36*Math.sin(latitude*rad)**2});
   }
   if(i===5)surface('north-exchange',inv.activeAreaM2[0],85,inv.withdrawnSurfaceKg[0],.46);
   if(i===0){surface('south-margin-scenario',inv.activeAreaM2[1],-83.5,inv.withdrawnSurfaceKg[1],.43);
     if(o.southTrap)surface('south-CO2-thermostat',C.sc,-87,0,.60);}
   surface('ground',a-sum(parts.map(c=>c.A)),lat,0,.25);
   return {lat,lo,hi:edges[i+1],A:a,air:a*p(o.airPrUm,'air')*.001,parts};
 });
 const mobile0=sum(cells.map(c=>c.air+sum(c.parts.map(s=>s.mass))));
 return {o,inv,cells,mobile0,initialAirKg:sum(cells.map(c=>c.air)),maxWaterEnergyResidualWm2:0,
   latentUpJ:0,latentDownJ:0,trapExternalJ:0,edgeCrossingKg:0,age:0};
}
export function measure(s){
 const atm=sum(s.cells.map(c=>c.air)),ice=sum(s.cells.flatMap(c=>c.parts.map(v=>v.mass)));
 return {airKg:atm,surfaceKg:ice,airPrUm:1000*atm/AREA,mobileErrorKg:atm+ice-s.mobile0,
   northPrUm:s.cells.at(-1).air/s.cells.at(-1).A*1000,southPrUm:s.cells[0].air/s.cells[0].A*1000,
   trap:s.cells[0].parts.find(v=>v.kind==='south-CO2-thermostat')?.mass||0,
   weightPa:C.g*atm/AREA};
}
export function step(s,dtDay=1,driver={}){
 if(!(dtDay>0&&dtDay<=1))throw RangeError('dt in 0..1 Earth days');
 const {o}=s,dt=dtDay*C.day,orb=orbit(s.age+dtDay/2,driver.ls0??0);
 const pd=driver.dryPa??o.modernDryPa, md=driver.dryMolarKg??C.Md, dT=driver.deltaK??0;
 if(!(pd>0&&md>0&&Number.isFinite(dT)))throw RangeError('external dry boundary');
 // An explicit hypothetical IR perturbation that gives a reference 210K body's
 // quoted temperature anomaly, not an available geological J budget or a live feedback.
 const IR=20+C.eps*C.sigma*((210+dT)**4-210**4);
 for(const c of s.cells){
   const W=c.air/c.A,a=airDiagnostic(W,pd,md,o.boundaryFraction),tg=210-30*Math.sin(c.lat*rad)**2+dT;
   const rho=a.P*a.meanMolarKg/(C.R*tg),epsilon=C.Mw/md;
   let airFlux=0;
   for(const v of c.parts){
     // Optional one-way sensitivity only: spatially overlapping solid CO2 buries
     // existing ice on advance; fresh deposition lies on top. Retreat only re-exposes ice.
     const cover=driver.cover?.(c,v)??0;
     if(!Number.isFinite(cover)||cover<0||cover>1)throw RangeError('cover fraction');
     const prev=v.cover??0, buried=v.buried??0;
     const next=cover>prev?buried+(v.mass-buried)*(cover-prev)/(1-prev)
               :cover<prev?buried*cover/prev:buried;
     v.buried=clamp(next,0,v.mass);v.cover=cover;
     const oldT=v.T,short=o.solar?insolation(v.lat,orb)*(1-v.albedo):0;
     const deep=210-30*Math.sin(v.lat*rad)**2+dT; // externally prescribed substrate boundary
     const flux=T=>{
       if(!o.exchange)return 0;
       // Extrapolation above triple T forbidden. A remaining warm stock below is a stop, never a liquid claim.
       const es=saturationPa(clamp(T,110.00001,273.16)),qs=epsilon*es/(a.P-(1-epsilon)*Math.min(es,a.P));
       const rate=o.windExchange*rho*(Math.min(1,qs)-a.q);
       // Multiple surfaces may not overdraw their shared air in one step.
       return clamp(rate*dt,-W,(v.mass-v.buried)/v.A);
     };
     const net=T=>short+IR-C.eps*C.sigma*T**4+.4*(deep-T);
     const residual=T=>o.surfaceCapacity*(T-oldT)/dt-net(T)+C.L*flux(T)/dt;
     let T;
     if(v.kind==='south-CO2-thermostat'){
       // External heat sink/source; NOT an infinite model CO2 mass used as an H2O source.
       const pco2=driver.pCO2Pa??pd*.953;
       if(!(pco2>0&&pco2<5.18e5))throw RangeError('dry frost boundary');
       T=3182.48/(27.9546-Math.log(pco2)); s.trapExternalJ+=residual(T)*dt*v.A;
     }else{
       let lo=90,hi=380;if(residual(lo)>0||residual(hi)<0)throw RangeError('thermal bracket');
       for(let j=0;j<37;j++){const m=(lo+hi)/2;if(residual(m)>0)hi=m;else lo=m;}
       T=(lo+hi)/2; s.maxWaterEnergyResidualWm2=Math.max(s.maxWaterEnergyResidualWm2,Math.abs(residual(T)));
     }
     let m=flux(T)*v.A;
     if(m>0)m=Math.min(m,v.mass);
     if(T>=273.16&&v.mass-m>1e-8*v.A)
       throw RangeError('ice-only experiment reached possible liquid; stop, not modelled');
     v.mass-=m;airFlux+=m;v.T=T;
     if(m>=0)s.latentUpJ+=m*C.L;else s.latentDownJ-=m*C.L;
   }
   c.air+=airFlux;if(c.air<0&&c.air>-1e-3)c.air=0;
   if(c.air<0||!Number.isFinite(c.air))throw Error('invalid air');
 }
 if(o.transport){ // symmetric nearest-neighbour conductances, finite donor, fixed zonal areas
   const x=s.cells,d=x.map(()=>0),k=1-Math.exp(-dtDay/o.mixDays);
   for(let j=0;j<x.length-1;j++){
     const l=x[j],r=x[j+1];
     const f=(l.air/l.A-r.air/r.A)*(l.A*r.A/(l.A+r.A))*Math.min(k,.49);
     d[j]-=f;d[j+1]+=f;if(j===2)s.edgeCrossingKg+=f;
   }x.forEach((v,j)=>v.air+=d[j]);
 }
 s.age+=dtDay;return s;
}
export function experiment(opts={},years=4,{dtDay=1,driver=()=>({}),ls0=0}={}){
 const s=genesis(opts),stats=[],marks=[];let min=Infinity,max=0,nMax=0,sMax=0,lsN=0,lsS=0,maxErr=0,total=0,n=0;
 for(let it=0;it<Math.round(years*C.year/dtDay);it++){
   step(s,dtDay,{ls0,...driver(s.age+dtDay/2)});const a=measure(s),ls=orbit(s.age,ls0).ls;
   maxErr=Math.max(maxErr,Math.abs(a.mobileErrorKg));min=Math.min(min,a.airKg);max=Math.max(max,a.airKg);
   n++;total+=a.airKg;
   if(a.northPrUm>nMax){nMax=a.northPrUm;lsN=ls;}if(a.southPrUm>sMax){sMax=a.southPrUm;lsS=ls;}
   if([1,60,180,365,687,1374].includes(s.age))marks.push({day:s.age,airKg:a.airKg,groundIceKg:a.surfaceKg,trapKg:a.trap});
   if(Math.abs(s.age/C.year-Math.round(s.age/C.year))<1e-9){
     stats.push({year:Math.round(s.age/C.year),minKg:min,maxKg:max,meanKg:total/n,
       northPeakPrUm:nMax,northPeakLs:lsN,southPeakPrUm:sMax,southPeakLs:lsS,finalAirKg:a.airKg,trapKg:a.trap});
     min=Infinity;max=0;nMax=0;sMax=0;lsN=0;lsS=0;total=0;n=0;
   }
 }
 return {stats,marks,closure:{activeKg:s.mobile0,maxAbsoluteKg:maxErr,maxRelative:maxErr/(s.mobile0||1),
   maxSurfaceEnergyResidualWm2:s.maxWaterEnergyResidualWm2,
   latentResidualJ:s.latentUpJ-s.latentDownJ-C.L*(measure(s).airKg-s.initialAirKg),
   thermostatExternalNetJ:s.trapExternalJ},inventory:s.inv};
}
