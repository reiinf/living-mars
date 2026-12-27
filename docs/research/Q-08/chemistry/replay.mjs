// Independent copy of the V6 column step's balances; both controls use the same
// bisection and signed vapor exchange. Candidate changes only the binary ice liquidus
// (and the undissolved endpoint/aw derived from it), not weather, porosity, energy or stock.
import {curves,requiredWt,solution,Lf,Ls,Lv,Rv,T0,Tr,Pt,H2OM,checkNN} from './chemistry.mjs';
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x)), nn=n=>Number.isFinite(n)&&n>=0;
const sat=(t,L)=>Pt*Math.exp(L/Rv*(1/Tr-1/Math.max(1e-6,T0+t)));
const pv=(v,p,m)=>p*v/(m*H2OM+v);
function cap(P,S,c){
 if(P>Pt)return Infinity;if(!P||!S)return 0;
 const inv=(Lv/Tr+Lf/T0-Rv*Math.log(P/Pt))/Ls,d=T0-1/inv;
 if(d>=c.maxDep)return 0;if(d<=0)return Infinity;
 const w=requiredWt(d,c);return S*(1-w)/w;
}
export function enthalpy(s,C){return C*s.groundTempC+Lf*s.liquid+Ls*s.vapor;}
export function step(old,local,P,p,c,access=1){
 checkNN(old.ice,old.liquid,old.vapor,P,access);if(access>1||!Number.isFinite(local)||local<=-T0||!Number.isFinite(old.groundTempC)||old.groundTempC<=-T0)throw RangeError('Некорректная ячейка');
 let {ice,liquid,vapor,groundTempC:T}=old;
 const C=p.heatCapacityMJ,S=p.saltKgM2*access,limit=cap(P,S,c),Q=C*(local-T)*(-Math.expm1(-p.conductanceWPerK*.0864/C));
 T+=Q/C;
 function fusion(){
  const upper=Math.max(liquid,Math.min(ice+liquid,limit)),h=C*T+Lf*liquid;
  if(!upper)return;
  // Fixed enthalpy H = C*T + Lf*q, with finite H2O and no simultaneous creation of salt.
  function canMelt(q){
   const t=(h-Lf*q)/C;if(t>=0)return true;if(t< -c.maxDep||!S)return false;
   return S/(S+q)>=requiredWt(-t,c);
  }
  let q=0;if(canMelt(upper))q=upper;
  else if(canMelt(0)){
   let lo=0,hi=upper;for(let i=0;i<55;i++){const m=(lo+hi)*.5;if(canMelt(m))lo=m;else hi=m;}q=(lo+hi)*.5;
  }
  const d=clamp(q-liquid,-liquid,ice);liquid+=d;ice-=d;T-=Lf*d/C;
 }
 fusion();
 function exchange(wet){
  const L=wet?Lv:Ls,stock=wet?liquid:ice;
  const eq=(t,w)=>sat(t,L)*(wet?solution(w,S,c).aw:1);
  const a=eq(T,liquid),diff=pv(vapor,P,p.dryGasMolM2)-a;if(Math.abs(diff)<1e-13)return false;
  const dir=diff<0?1:-1;let hi=dir>0?Math.min(stock,(T+T0-1e-6)*C/L):vapor;if(!hi)return false;
  const limit=hi,r=m=>dir*(pv(vapor+dir*m,P,p.dryGasMolM2)-eq(T-dir*L*m/C,Math.max(0,liquid-dir*m)));
  let rhi=r(hi);const exhausted=rhi<=0;
  if(!exhausted){let lo=0,rlo=dir*diff;for(let i=0;i<29;i++){const m=(lo+hi)*.5,v=r(m);
    if(v<0){lo=m;rlo=v;}else{hi=m;rhi=v;}}
   hi=clamp(rhi>rlo?lo-rlo*(hi-lo)/(rhi-rlo):(lo+hi)/2,lo,hi);
  }
  const frac=dir>0&&P<a?1:p.vaporExchangeFraction,m=Math.min(limit,hi*frac),d=dir*m;
  if(wet)liquid-=d;else ice-=d;vapor+=d;T-=L*d/C;return dir>0&&exhausted&&m===stock;
 }
 if(ice+liquid+vapor>0&&p.vaporExchangeFraction>0){
  const wet=liquid>0||(ice===0&&T>=solution(liquid,S,c).tf&&limit>0);
  if(exchange(wet)&&(wet?ice:liquid)>0)exchange(!wet);
 }
 fusion();const state={ice,liquid,vapor,groundTempC:T},s=solution(liquid,S,c),chargeMol=s.dissolved/.05844277;
 return {state,heatMJ:Q,heatResidualMJ:enthalpy(state,C)-enthalpy(old,C)-Q,
   accessibleSaltKg:S,inertSaltKg:p.saltKgM2-S,solidSaltKg:s.solid,dissolvedSaltKg:s.dissolved,aw:liquid?s.aw:null,
   wt:s.wt,openKg:Math.max(0,liquid-p.poreRetentionKgM2),NaPlusMol:chargeMol,ClMinusMol:chargeMol};
}
