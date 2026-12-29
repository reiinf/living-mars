// Q23 opt-in only: NOT imported in world.js or canonical checkpoint fingerprints.
// Canonical VIII coefficients, fixed daily atmosphere, local masses in kg/m²; heat MJ/m².
import {HYDROLOGY_SITES, diagnoseHydrology, stepHydrologyTimed} from './hydrology.js';
import {NACL_BINARY_ID, MAX_DEP, MAX_WT, binaryEquilibrate, binaryMeltPoint, wtAtDepression} from './nacl-liquidus.js';
const LF=.334, LV=2.500, LS=LF+LV, RV=.0004615, T0=273.15, TRIPLE=6.11657, TK=273.16, DAY=86400;
const part=(s,C)=>C*s.groundTempC+LF*s.liquid;
const flatT=S=>S?-MAX_DEP:0;
const clamp=(v,l,h)=>Math.max(l,Math.min(h,v));
const flows0=()=>({melt:0,freeze:0,sublimation:0,evaporation:0,deposition:0,condensation:0});
const unsupported=s=>{throw new RangeError('Outside Q23 normal-rate/domain: '+s)};
// Same inverse pressure ceiling as model VIII. A low-P, cold all-ice state is allowed;
// an active ceiling or metastable existing brine is a DIFFERENT mathematical problem.
function pressureCap(P,S){
 if(P>TRIPLE)return Infinity;
 if(!P||!S)return 0;
 const depression=T0-1/((LV/TK+LF/T0-RV*Math.log(P/TRIPLE))/LS);
 if(depression>=MAX_DEP)return 0;if(depression<=0)return Infinity;
 const w=wtAtDepression(depression);return S*(1-w)/w;
}
function fastGuard(s,f,p,cap){
 if(!p.vaporExchangeFraction)return;
 const liq=s.liquid>0||(s.ice===0&&s.groundTempC>=binaryMeltPoint(s.liquid,p.saltKgM2)&&cap>0);
 const m=liq?s.liquid:s.ice;
 if(!(m>0))return;
 const L=liq?LV:LS,aw=liq?Math.exp(-LF/RV*(1/(T0+binaryMeltPoint(s.liquid,p.saltKgM2))-1/T0)):1;
 const eq=TRIPLE*Math.exp(L/RV*(1/TK-1/(T0+s.groundTempC)))*aw;
 if(f.pressureMbar<eq)unsupported('instantaneous pressure-driven vapor exchange');
}
// 8-point Gauss-Legendre. Only numerical coefficients, not climate parameters.
const QUAD_X=[.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363];
const QUAD_W=[.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763];
function quad8(fn,l,h){
 const m=(l+h)*.5,r=(h-l)*.5;let sum=0;
 for(let i=0;i<4;i++){const d=r*QUAD_X[i];sum+=QUAD_W[i]*(fn(m-d)+fn(m+d));}
 return r*sum;
}
function integral(fn,lo,hi,depth=0){
 if(hi===lo)return 0;
 const whole=quad8(fn,lo,hi),m=(lo+hi)*.5,left=quad8(fn,lo,m),right=quad8(fn,m,hi);
 if(Math.abs(left+right-whole)<=2e-13*Math.max(1,Math.abs(left+right)))return left+right;
 if(depth>=14)throw Error('Q23 quadrature did not converge');
 return integral(fn,lo,m,depth+1)+integral(fn,m,hi,depth+1);
}
// Binary branch q(T)=S*(1/w(-T)-1) when not eutectic or mass-limited.
// d(C*T+Lf*q)/dT = C+Lf*S*w'(-T)/w². Reparametrize with
// u=-log[(A-T)/(A-Tstart)]: integral C_eff(T(u)) du = conductance * seconds * 1e-6.
// Sensitive, latent plateau and bounded curve are crossed at their actual boundary times.
function halfHeat(s,conditions,p,t,cap){
 const A=conditions.localTempC; fastGuard(s,conditions,p,cap);
 const C=p.heatCapacityMJ,S=p.saltKgM2,m=s.ice+s.liquid,tf=flatT(S),tfFull=m?binaryMeltPoint(m,S):tf;
 const qe=Math.min(m,S?S*(1-MAX_WT)/MAX_WT:m);
 const hb=C*tf,he=hb+LF*qe,ht=C*tfFull+LF*m;
 let h=part(s,C),b=p.conductanceWPerK*t*1e-6;
 function unpack(h){
   let q;if(m===0||h<=hb)q=0;else if(h>=ht)q=m;else if(h<=he)q=clamp((h-hb)/LF,0,qe);
   else q=binaryEquilibrate(m,h,C,LF,S);
   if(q>cap)unsupported('active fusion pressure ceiling');
   return {ice:m-q,liquid:q,vapor:s.vapor,groundTempC:(h-LF*q)/C};
 }
 let z=unpack(h);fastGuard(z,conditions,p,cap); // instantaneous pre-equilibration is already present in canonical law
 if(s.liquid>cap)unsupported('metastable initial brine');
 let heat=0,melted=Math.max(0,z.liquid-s.liquid),frozen=Math.max(0,s.liquid-z.liquid);
 // Enter next segment according to sign: equality at a boundary must not repeat a zero-time event.
 for(let i=0;b>0&&i<6;i++){
   const T=z.groundTempC,delta=A-T;
   if(delta===0)break;
   const up=delta>0;
   const solid=m===0||(h<hb||(h===hb&&!up));
   const liquid=!solid&&(h>ht||(h===ht&&up));
   const flat=!solid&&!liquid&&(h<he||(h===he&&!up)||he===ht);
   const sensible=solid||liquid;let split=false,newH=h;
   if(sensible){
     const boundary=solid&&up&&m>0?hb:liquid&&!up?ht:null;
     const e=(boundary===null)?Infinity:(boundary-h)/(C*delta);
     const cost=(e>=0&&e<1)?-C*Math.log1p(-e):Infinity;
     if(cost<=b){newH=boundary;b-=cost;split=true;}
     else {newH=h+C*delta*(-Math.expm1(-b/C));b=0;}
   }else if(flat){
     const end=up?he:hb, drive=A-tf;
     if(drive===0)break;
     const cost=(end-h)/drive;
     if(cost>=0&&cost<=b){newH=end;b-=cost;split=true;}
     else {newH=h+drive*b;b=0;}
   }else{
     const endT=up?tfFull:tf,endH=up?ht:he,portion=(endT-T)/delta;
     const eventU=portion>=0&&portion<1?-Math.log1p(-portion):Infinity;
     let hi=Math.min(b/C,eventU);
     const temp=u=>T+delta*(-Math.expm1(-u));
     const capAt=u=>{
       const d=clamp(-temp(u),-tfFull,MAX_DEP),w=wtAtDepression(d),deriv=(1.78+d*(-.0884+.001671*d))*.01;
       return C+LF*S*deriv/(w*w);
     };
     const hiCost=integral(capAt,0,hi);
     if(hi===eventU&&hiCost<=b){newH=endH;b-=hiCost;split=true;}
     else {
       let lo=0,u=clamp(b/capAt(0),0,hi),done=false;
       for(let n=0;n<45;n++){
         const err=integral(capAt,0,u)-b;
         if(Math.abs(err)<=2e-13*Math.max(1,b)){done=true;break;}
         if(err>0)hi=u;else lo=u;
         const next=u-err/capAt(u);
         u=(next>lo&&next<hi)?next:(lo+hi)*.5;
       }
       if(!done)throw Error('Q23 curved heat solve did not converge');
       const te=temp(u),w=wtAtDepression(clamp(-te,-tfFull,MAX_DEP));
       newH=C*te+LF*clamp(S*(1/w-1),qe,m);b=0;
     }
   }
   heat+=newH-h;h=newH;const before=z;z=unpack(h);fastGuard(z,conditions,p,cap);
   melted+=Math.max(0,z.liquid-before.liquid);frozen+=Math.max(0,before.liquid-z.liquid);
   if(!split)break;
   if(i===5)throw Error('Q23 heat branch loop');
 }
 return {state:z,heat,melted,frozen};
}
// Adiabatic vapor step. On a single unchanged condensed phase its target stays
// fixed at conserved H. Around a dwindling brine donor a frozen full-step target
// can spuriously exhaust liquid and let ice sublimate later; solve that branch.
function adiabatic(s,conditions,p,dt,overrides,cap){
 const options={...overrides,conductanceWPerK:0},W=s.ice+s.liquid+s.vapor;
 const tau=-Math.log1p(-p.vaporExchangeFraction)/DAY;
 const make=(st,flows)=>({state:st,flows});
 function trial(a,h){
   fastGuard(a,conditions,p,cap);
   const r=stepHydrologyTimed(a,conditions,h,options),z=r.state,f=r.flows;
   fastGuard(z,conditions,p,cap);
   // Native stock limit: even putting the whole donor into vapor at the
   // single-phase, adiabatically cooled terminal T leaves it undersaturated.
   // Checking pressure directly avoids mistaking ~1 ulp of fusional adjustment for a new regime.
   const endTK=T0+a.groundTempC-LV*a.liquid/p.heatCapacityMJ,endV=a.vapor+a.liquid;
   const endEquil=TRIPLE*Math.exp(LV/RV*(1/TK-1/Math.max(1e-6,endTK)))*
     Math.exp(-LF/RV*(1/(T0+binaryMeltPoint(0,p.saltKgM2))-1/T0));
   const donorLimited=a.liquid>0&&f.evaporation>0&&endTK>1e-6&&
     conditions.pressureMbar*endV/(p.dryGasMolM2*.01801528+endV)<=endEquil;
   const qm=p.saltKgM2?p.saltKgM2*(1-MAX_WT)/MAX_WT:Infinity;
   // At the eutectic (and pure-water zero plateau), shrinking q stays on the
   // same plateau. If a single-phase root is donor-limited at the start it
   // remains so: v+q declines, and saturating vapor pressure at T-Lv*q/C
   // increases while activity stays at its plateau value. The exact existing
   // continuous law is dq/dt=-(Ls/Lf)lambda*q, not q -> 0 at finite time.
   if(donorLimited&&a.liquid<=qm&&Math.abs(a.groundTempC-flatT(p.saltKgM2))<=2e-13){
     const dq=-a.liquid*Math.expm1(-(LS/LF)*tau*h),dv=LF/LS*dq;
     const flows=flows0();flows.evaporation=dv;flows.freeze=dq-dv;
     const st={ice:a.ice+flows.freeze,liquid:a.liquid*Math.exp(-(LS/LF)*tau*h),vapor:a.vapor+dv,groundTempC:a.groundTempC};
     fastGuard(st,conditions,p,cap);
     return {r:make(st,flows),sensitive:false};
   }
   const switched=(a.liquid>0)!==(z.liquid>0)||(a.ice>0)!==(z.ice>0);
   return {r,sensitive:donorLimited||switched};
 }
 const add=(a,b)=>{const F=flows0();for(const k of Object.keys(F))F[k]=a.flows[k]+b.flows[k];return make(b.state,F);};
 // Embedded full vs two half applications only near a finite donor/phase
 // boundary. Tolerance/depth bound numerical error, never add heat/water.
 function advance(a,h,dep=0,well=false){
   const full=trial(a,h);
   if(!full.sensitive&&!well)return full.r;
   const l=trial(a,h/2),r=trial(l.r.state,h/2),two=add(l.r,r.r);
   const x=full.r.state,y=two.state;
   const err=Math.max(Math.abs(x.liquid-y.liquid),Math.abs(x.vapor-y.vapor),
      p.heatCapacityMJ/LS*Math.abs(x.groundTempC-y.groundTempC));
   if(err<=1e-10*Math.max(1,W))return two;
   if(dep>=22)throw Error('Q23 adiabatic boundary refinement did not converge');
   const left=advance(a,h/2,dep+1,true);
   return add(left,advance(left.state,h/2,dep+1,true));
 }
 return advance(s,dt);
}
const chargeFusion=(f,x)=>{f.melt+=x.melted;f.freeze+=x.frozen;};
/**
 * Research-only standalone column; ordinary VIII and Q21 paths are untouched.
 * Positive dt at most one physical Earth day; explicit bodnar-1993 diagram.
 * Native adiabatic finite vapor target, with an exact branch for a dwindling
 * donor on a melting plateau and adaptive phase-boundary treatment. Its general
 * mixed-phase frozen-target
 * step is not an exact continuous flow. Symmetric ordering != universal order 2.
 */
export function stepHydrologyCoupled(old,conditions,seconds,overrides){
 if(!(Number.isFinite(seconds)&&seconds>0&&seconds<=DAY))throw RangeError('Q23 dt outside (0,86400] s');
 if(conditions.liquidus!==NACL_BINARY_ID)unsupported('only VIII binary diagram');
 diagnoseHydrology(old,conditions,overrides); // validate original API including typed coefficients
 const p=overrides==null?HYDROLOGY_SITES[conditions.siteId]:{...HYDROLOGY_SITES[conditions.siteId],...overrides};
 if(p.vaporExchangeFraction===1)unsupported('instantaneous daily exchange fraction');
 const C=p.heatCapacityMJ,cap=pressureCap(conditions.pressureMbar,p.saltKgM2),f=flows0();
 const a=halfHeat(old,conditions,p,seconds*.5,cap);chargeFusion(f,a);
 const x=adiabatic(a.state,conditions,p,seconds,overrides,cap);
 if(x.state.liquid>cap)unsupported('post-exchange pressure ceiling');
 for(const k of Object.keys(f))f[k]+=x.flows[k];
 const b=halfHeat(x.state,conditions,p,seconds*.5,cap);chargeFusion(f,b);
 const z=b.state,diag=diagnoseHydrology(z,conditions,overrides);
 return {state:z,flows:f,diagnostics:{...diag,boundaryHeatMJ:a.heat+b.heat,sensibleHeatMJ:C*(z.groundTempC-old.groundTempC),latentHeatMJ:LF*(z.liquid-old.liquid)+LS*(z.vapor-old.vapor)},coverage:diag.coverage};
}
