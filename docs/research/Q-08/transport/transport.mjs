// Q-08 finite local spill test. Masses are kg in TWO half-square-metre cells together,
// not kg per cell extrapolated to a basin. A research-only fork: no writer or timeline.
export const LF=334000, LS=2834000, G=3.71;
const LV=LS-LF, CW=2400, CS=850, M=0.01801528, Rv=461.5, EUT=.233;
const dissolved=(l,s)=>Math.min(s,l*EUT/(1-EUT));
const tf=(l,s)=>s===0?0:-21.1/EUT*Math.min(EUT,s/(s+l));
const aw=(l,s)=>Math.exp(-LF/Rv*(1/(273.15+tf(l,s))-1/273.15));
const sat=(t,lat)=>6.11657*Math.exp(lat/Rv*(1/273.16-1/(t+273.15)));
const sum=(a,f)=>a.reduce((r,x)=>r+f(x),0);
const finite=v=>Number.isFinite(v);
const eps=1e-12;
// Nominal lab geometry, not Hellas terrain. Section is a primed porous interface,
// NOT an assumed open river; A_link = 10 cm × 1 mm, constituent pore fluid is
// part of (not additional to) the original immobile inventory. Liquid discharge
// across a boundary is NOT transit time/particle arrival across half a metre.
export const BASIS=Object.freeze({
  hours:1,stepS:5,slopeDeg:14,horizontalM:.5,pondM2:.01,sectionM2:.0001,sillM:.001,
  labK:1.31e-3,refNu:1.0e-6,density:1060,viscosity:.003,porosity:.44,
  exchangePerDay:.22,skyK:null,emissivity:.97,capacityShiftKg:0,
  skinThicknessM:.003,volumetricCapacity:1e6
});
function validate(f,o){
 for(const k of Object.keys(o))if(!(k in BASIS))throw Error('Unknown option: '+k);
 if(![f.ice,f.liquid,f.vapor,f.saltTotal,f.saltDissolved,f.poreRetainedKg,f.exposedKg,
      f.poreCapacityKg,f.dryMol,f.columnHeatCapacityJK].every(v=>finite(v)&&v>=0)||
    !finite(f.temperatureC)||f.temperatureC<=-273.15||!finite(f.pressureMbar)||f.pressureMbar<=0||
    f.poreRetainedKg>f.poreCapacityKg+eps||f.saltDissolved>f.saltTotal+eps||
    Math.abs(f.liquid-f.poreRetainedKg-f.exposedKg)>1e-9)throw Error('Invalid canonical frame');
 for(const k of ['hours','stepS','horizontalM','pondM2','density','viscosity','refNu','volumetricCapacity',
 'skinThicknessM','porosity'])if(!finite(o[k])||o[k]<=0)throw Error('Invalid '+k);
 for(const k of ['labK','sectionM2','sillM','capacityShiftKg','slopeDeg','exchangePerDay','emissivity'])
   if(!finite(o[k])||o[k]<0)throw Error('Invalid '+k);
 if(o.slopeDeg>=70||o.porosity>1||o.pondM2>.5||o.emissivity>1||o.exchangePerDay>=1||
    o.capacityShiftKg>f.poreRetainedKg/2||o.hours>72||o.hours*3600/o.stepS>500000||
    (o.skyK!==null&&(!finite(o.skyK)||o.skyK<130||o.skyK>330)))throw Error('Out of experiment domain');
}
const liquidFor=(w,s,trial)=>{ // fixed-enthalpy brine/ice; excluded hydration and salt latent heat
 if(w<=0||trial(0)<=tf(0,s))return 0;
 if(trial(w)>=tf(w,s))return w;
 let lo=0,hi=w;for(let i=0;i<48;i++){const m=(lo+hi)/2;if(trial(m)>tf(m,s))lo=m;else hi=m;}
 return (lo+hi)/2;
};
function balancePhase(c){
 const C=c.skinC+CW*(c.cond+c.v)+CS*c.s;
 const tFor=l=>(c.h-LF*l-LS*c.v)/C;
 c.l=liquidFor(c.cond,c.s,tFor);c.t=tFor(c.l);
}
function part(f,o,i,drop){
 const shift=o.capacityShiftKg,cap=f.poreCapacityKg/2+(i?shift:-shift);
 const pore=Math.min(f.poreRetainedKg/2,cap),liquid=f.liquid/2-pore;
 const ratio=f.liquid>0?f.saltDissolved/f.liquid:0;
 const surfaceSalt=liquid*ratio,bedSalt=f.saltTotal/2-surfaceSalt;
 const skinC=o.pondM2*o.skinThicknessM*o.volumetricCapacity,v=f.vapor/2,t=f.temperatureC;
 const c={z:i?0:drop,bedIce:f.ice/2,pore,cap,bedSalt,skinC,v,dryMol:f.dryMol/2,
   s:surfaceSalt,cond:liquid,l:liquid,t};
 const C=skinC+CW*(liquid+v)+CS*surfaceSalt,bedC=f.columnHeatCapacityJK/2-C;
 if(bedC<=0)throw Error('Skin exceeds available heat capacity');
 c.h=C*t+LF*liquid+LS*v;c.bedH=bedC*t+LF*pore;
 return c;
}
const mWater=c=>c.cond+c.v+c.bedIce+c.pore;
const mSalt=c=>c.s+c.bedSalt;
const closure=cells=>({waterKg:sum(cells,mWater),saltKg:sum(cells,mSalt),
   H:sum(cells,c=>c.h+c.bedH),U:sum(cells,c=>G*c.z*(mWater(c)+mSalt(c)))});
const solution=c=>c.l+dissolved(c.l,c.s);
function cooling(c,o,dt){
 if(o.skyK===null)return 0;
 // An explicitly recorded, outwards-only net IR sink on the hypothetical patch.
 // No heat supplied by atmosphere, ice, a second impact, or the prescribed climate.
 const T=c.t+273.15,qr=Math.max(0,o.emissivity*5.670374419e-8*(T**4-o.skyK**4))*dt*o.pondM2;
 const C=c.skinC+CW*(c.cond+c.v)+CS*c.s;
 const q=Math.min(qr,C*Math.max(0,T-o.skyK));c.h-=q;return q;
}
function exchange(c,f,o,dt,flows){
 if(o.exchangePerDay===0)return;
 const liq=c.l>1e-15,ice=c.cond-c.l;
 // Inactive pore/bed ice is never used as a new donor. Dry facets can still acquire frost/dew.
 const liquidSide=liq||(ice===0&&c.t>=tf(0,c.s));
 const pSat=liquidSide?sat(c.t,LV)*aw(c.l,c.s):sat(c.t,LS);
 if(pSat>=f.pressureMbar)throw Error('Boiling regime outside test domain');
 const target=c.dryMol*M*pSat/(f.pressureMbar-pSat);
 const alpha=-Math.expm1(dt/86400*Math.log1p(-o.exchangePerDay));
 const dm=Math.max(-c.v,Math.min(liquidSide?c.l:ice,(target-c.v)*alpha));
 c.cond-=dm;c.v+=dm;
 if(dm>0)flows[liquidSide?'evapKg':'sublimeKg']+=dm;
 if(dm<0)flows[liquidSide?'dewKg':'frostKg']-=dm;
 // H does not change; heating/cooling from latent heat is paid at the phase solve.
}
function move(c,d,w,kind){
 if(!(w>0))return 0;
 // Solids (including precipitated salt) cannot ride with solution, and no salt evaporates.
 const s=w*dissolved(c.l,c.s)/c.l,h=w*(LF+CW*c.t)+s*CS*c.t;
 c.cond-=w;c.s-=s;c.h-=h;c.l-=w;
 if(kind==='pore'){d.pore+=w;d.bedSalt+=s;d.bedH+=h;}
 else {d.cond+=w;d.s+=s;d.h+=h;d.l+=w;}
 return s;
}
function summarize(c){
 return {bedIceKg:c.bedIce,poreKg:c.pore,poreCapacityKg:c.cap,bedSaltKg:c.bedSalt,
  skinIceKg:c.cond-c.l,surfaceWaterKg:c.l,vaporKg:c.v,surfaceSaltKg:c.s,
  dissolvedSurfaceSaltKg:dissolved(c.l,c.s),temperatureC:c.t};
}
export function runCellPair(frame,options={}){
 const o={...BASIS,...options};validate(frame,o);
 const drop=o.horizontalM*Math.tan(o.slopeDeg*Math.PI/180),length=Math.hypot(o.horizontalM,drop);
 const k=o.labK*o.refNu/9.81, KM=k*o.density*G/o.viscosity; // K-Earth (m/s) -> intrinsic k -> K-Mars
 const c=[part(frame,o,0,drop),part(frame,o,1,drop)],base=closure(c);
 const holdUpSolKg=o.sectionM2*length*o.porosity*o.density;
 const canPrimeFromExisting=holdUpSolKg<=sum(c,x=>x.pore+dissolved(x.pore,x.bedSalt))+eps;
 const initial=c.map(summarize),F={crossedWaterKg:0,crossedSaltKg:0,absorbedWaterKg:0,
  evapKg:0,sublimeKg:0,dewKg:0,frostKg:0,netSkinFreezeKg:0,irToSpaceJ:0,frictionHeatJ:0};
 for(let remain=o.hours*3600;remain>1e-9;){
  const dt=Math.min(remain,o.stepS);remain-=dt;
  for(const a of c){
   F.irToSpaceJ+=cooling(a,o,dt);balancePhase(a);exchange(a,frame,o,dt,F);balancePhase(a);
   // Gravity-only saturated-conductivity intake; no measured sorptivity. No available
   // receiver pore capacity at homogeneous VI first exposure. Repartition control only.
   const w=Math.min(a.l,Math.max(0,a.cap-a.pore),KM*o.pondM2*o.density*dt*(a.l? a.l/solution(a):0));
   if(w>0){move(a,a,w,'pore');F.absorbedWaterKg+=w;balancePhase(a);}
  }
  const [a,b]=c, ma=solution(a),mb=solution(b),rhoA=o.density*o.pondM2;
  const hA=ma/rhoA,hB=mb/rhoA;
  // Slope-driven, already saturated edge only. The bounded tailwater correction
  // can suppress the gravity gradient, not create lateral flow on flat ground.
  // Cell elevations are a lumped bed datum; mm-scale within-cell potential is omitted.
  const head=Math.max(0,Math.min(drop,drop+hA-hB));
  if(canPrimeFromExisting&&ma>0&&head>0&&hA>o.sillM){
   const sol=Math.min(KM*o.sectionM2*(head/length)*dt*o.density,
    Math.max(0,ma-rhoA*o.sillM),Math.max(0,(drop+hA-hB)*rhoA/2));
   const w=sol*a.l/ma,s=move(a,b,w,'across');
   F.crossedWaterKg+=w;F.crossedSaltKg+=s;
   const dissipated=G*drop*(w+s);
   b.h+=dissipated;F.frictionHeatJ+=dissipated;balancePhase(a);balancePhase(b);
  }
 }
 const end=closure(c);F.netSkinFreezeKg=sum(c,a=>a.cond-a.l)-sum(initial,a=>a.skinIceKg);
 const R={waterKg:end.waterKg-base.waterKg,saltKg:end.saltKg-base.saltKg,
  energyJ:(end.H-base.H)+(end.U-base.U)+F.irToSpaceJ};
 return {initial,final:c.map(summarize),...F,netFusionFreezeKg:F.netSkinFreezeKg-F.frostKg+F.sublimeKg,residual:R,totals:{waterKg:end.waterKg,saltKg:end.saltKg},
  geometry:{canPrimeFromExisting,dropM:drop,labK:o.labK,intrinsicKM2:k,marsKMs:KM,solutionKgToPrimeFromDry:holdUpSolKg,
    initialDonorPondDepthMm:(initial[0].surfaceWaterKg+initial[0].dissolvedSurfaceSaltKg)/(o.density*o.pondM2)*1000,
    lipMm:o.sillM*1000}};
}
