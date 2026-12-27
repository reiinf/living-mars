// Q-03F research operator. No world mutation, clock, file I/O, network, or injected mass.
// State: q_i equivalent *weight* mbar on the global sphere; ice in local kg/m².
export const G=3.71, AREA=4*Math.PI*3389500**2, KG_PER_MBAR=100*AREA/G;
import {YEAR,SIGMA,S0,weights,names,saturation,frost,geometry,solar,opacityProxy} from '../../../../src/cycles/polar.js';
export {YEAR,SIGMA,S0,weights,names,saturation,frost,geometry,solar};
export const DAY=86400, L=590000;
const PT=5179.5, pLo=saturation(85), M={co2:44.0095,n2:28.0134,ar:39.948,o2:31.9988,co:28.0101,other:40};
const abs=Math.abs;
const fixed=(x,min,max,id)=>{if(!Number.isFinite(x)||x<min||x>max)throw RangeError(id);return x;};
const checkArray=(a,n,min,max,id)=>{if(!Array.isArray(a)||a.length!==n)throw RangeError(id);a.forEach(x=>fixed(x,min,max,id));};
export const sumQ=q=>Object.values(q).reduce((a,b)=>a+b,0);
function gasMix(q){
  if(!q||Object.keys(q).length!==6)throw TypeError('six dry species');
  let b=0,n=0;
  for(const [k,m] of Object.entries(M)){
    fixed(q[k],0,1e4,k);
    if(k!=='co2'){b+=q[k];n+=q[k]*M.co2/m;}
  }
  return {b,n};
}
function pAtQ(x,b,n){return x===0?0:(x+b)*x/(x+n);}
export function partial(q){const {b,n}=gasMix(q);return pAtQ(q.co2,b,n);}
function qAtP(p,b,n){
  if(p===0)return 0;
  const a=b-p,d=Math.hypot(a,2*Math.sqrt(p*n));
  return a>=0?2*p*n/(d+a):(d-a)/2;
}
export const defaults=Object.freeze({
  capacity:2e6,transport:1,highTau:.45,albedo:.23,frostAlbedo:.55,transition:10,
  phase:true,orbit:'world',seasons:true
});
function validateParams(p) {
  fixed(p.capacity,1e5,1e8,'C');fixed(p.transport,0,3,'transport');
  fixed(p.albedo,0,1,'bare albedo');fixed(p.frostAlbedo,p.albedo,1,'frost albedo');
  fixed(p.transition,.001,1000,'ice cover threshold');fixed(p.highTau,.265,1,'opacity');
  if(typeof p.phase!=='boolean')throw TypeError('phase on/off');
}
function newTemp(old,C,dt,F,k,delta){
  const rhs=C*old+dt*F+L*delta;
  if(!(rhs>0))throw Error('Nonpositive enthalpy: reduce timestep');
  let t=old;
  for(let i=0;i<20;i++){const r=C*t+dt*k*t**4-rhs;t-=r/(C+4*dt*k*t**3);if(abs(r)<1e-6)break;}
  return t;
}
/** Flux F excludes outgoing LW and latent heat (W/m², local, inward positive);
 * k includes emissivity/grey proxy. Solve both poles' closing partial pressure
 * AND finite sensible + radiative + latent energy. No constant-mass N/S transfer.
 * ice arguments length 5 (low-lat group 0 must be zero). */
export function phaseStep(air,ice,T,F,k,C,dt,phase=true){
  const {b,n}=gasMix(air);
  checkArray(ice,5,0,1e7,'ice');checkArray(T,5,40,520,'T');checkArray(F,5,-1000,4000,'Q');fixed(k,1e-10,1e-6,'IR factor');
  fixed(C,1e5,1e8,'C');fixed(dt,1,DAY,'dt');
  if(ice[0]!==0)throw RangeError('frost ledger only for high latitudes');
  const qc=air.co2,burden=ice.reduce((a,x,i)=>a+x*weights[i]*G/100,0);
  const pm=pAtQ(qc+burden,b,n),po=pAtQ(qc,b,n);let d=[0,0,0,0,0];
  const demand=(i,t)=>Math.max(-ice[i],(C*(t-T[i])+dt*(k*t**4-F[i]))/L);
  // Negative means sublimation: at exhaustion, local surface may warm above frost.
  if(phase&&pm>0){
    if(pm>PT||pm<pLo)throw RangeError('Available carbon inventory outside scoring range');
    const tOpen=frost(po),dryUnchanged=burden===0&&tOpen!==null&&T.every((_,i)=>i===0||demand(i,tOpen)===0);
    if(!dryUnchanged){
      let lo=85,hi=frost(pm);const h=(t)=>{
        let req=0;for(let i=1;i<5;i++)req+=weights[i]*demand(i,t)*G/100;
        return qAtP(saturation(t),b,n)+req-qc;
      };
      if(h(lo)>0)throw RangeError('Closing equilibrium below studied frost interval');
      if(h(hi)<-1e-8)throw Error('Phase solve lost its upper bracket');
      for(let j=0;j<45;j++){const v=(lo+hi)/2;if(h(v)>0)hi=v;else lo=v;}
      d=ice.map((_,i)=>i===0?0:demand(i,lo));
    }
  }
  const cap=ice.map((m,i)=>m+d[i]),dq=d.reduce((v,x,i)=>v+weights[i]*x*G/100,0);
  const q={...air,co2:qc-dq};if(q.co2<0)throw Error('CO₂ overdraft');
  const temp=T.map((t,i)=>newTemp(t,C,dt,F[i],k,d[i]));
  const heat=d.map(x=>L*x),errs=d.map((x,i)=>C*(temp[i]-T[i])-L*x-dt*(F[i]-k*temp[i]**4));
  return {q,ice:cap,T:temp,delta:d,dq,latentLocalJm2:heat,energyResidualLocalJm2:errs,
    netFlux:F.map((s,i)=>s-k*temp[i]**4),frostK:frost(partial(q))};
}
export function capBurden(ice){return ice.reduce((s,x,i)=>s+x*weights[i]*G/100,0);}
export function caps(ice){return [1,3].map(i=>G/100*(weights[i]*ice[i]+weights[i+1]*ice[i+1]));}
export function begin(q,tempC=-63){
  gasMix(q);fixed(tempC+273.15,85,320,'Opening surface T');
  return {q:{...q},ice:[0,0,0,0,0],T:Array(5).fill(tempC+273.15),day:0};
}
export function runStep(s,opts={},dt=DAY,groundW=0){
  const p={...defaults,...opts};validateParams(p);fixed(groundW,0,1000,'explicit external thermal budget');
  const P=sumQ(s.q),pp=partial(s.q),tau=opacityProxy(pp,p.highTau);
  const k=SIGMA/(1+.75*tau),d=.5*100*P*1.3e-4*p.transport;
  const tr=s.T.map((t,i)=>i===0?0:d*(s.T[0]-t));tr[0]=-tr.reduce((a,x,i)=>a+weights[i]*x,0)/weights[0];
  const sun=solar(s.day+dt/(2*DAY),p.orbit,p.seasons),sw=s.ice.map((x,i)=>sun[i]*(1-p.albedo-(p.frostAlbedo-p.albedo)*x/(x+p.transition)));
  const F=sw.map((x,i)=>x+tr[i]+groundW);
  const step=phaseStep(s.q,s.ice,s.T,F,k,p.capacity,dt,p.phase);
  return {...step,day:s.day+dt/DAY,sw,transport:tr,groundW,tau,regime:pp>100?'uncalibrated high-p':pp>=6?'6–100 mbar fit':'low-p extension'};
}
