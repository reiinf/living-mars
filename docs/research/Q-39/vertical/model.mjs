// Research only. Directly reuses archived Q13/Q15 radiation, Q12 geometry and convection.
import {prepareLW,SIGMA} from '../../Q-13/energy/non-gray.mjs';
import {prepareColumn} from '../../Q-15/energy/vertical.mjs';
import {columnGeometry,convectiveAdjustment} from '../../Q-12/energy/column.mjs';
export const SOL=88775.244,YEAR=686.98*86400,E=.0934,OB=25.19*Math.PI/180,PERI=251*Math.PI/180,S0=586.2;
const rad=Math.PI/180, sum=a=>a.reduce((s,v)=>s+v,0);
export const defaults={p:636,cp:735,gravity:3.71,albedo:.25,epsSurface:1,surfaceCapacity:40000,sensible:.2,dt:120,weights:[.5,.5],greyAbs:.2,greySW:.05,pcFraction:.955,vis:0,sw:'equivalent',lw:'spectral',convection:true,solar:S0,deepCapacity:0,deepConductance:0};
export function meanAnomaly(ls){let nu=ls*rad-PERI,ea=2*Math.atan2(Math.sqrt(1-E)*Math.sin(nu/2),Math.sqrt(1+E)*Math.cos(nu/2));return ea-E*Math.sin(ea);}
export function orbit(t,ls0){let m=(meanAnomaly(ls0)+2*Math.PI*t/YEAR)%(2*Math.PI),ea=m;for(let j=0;j<8;j++)ea-=(ea-E*Math.sin(ea)-m)/(1-E*Math.cos(ea));let nu=2*Math.atan2(Math.sqrt(1+E)*Math.sin(ea/2),Math.sqrt(1-E)*Math.cos(ea/2));let ls=(nu+PERI+4*Math.PI)%(2*Math.PI);return {ls:ls/rad,decl:Math.asin(Math.sin(OB)*Math.sin(ls)),factor:1/(1-E*Math.cos(ea))**2};}
export function geometry(t,lat,lon0,ls0,solar=S0){const {decl,factor}=orbit(t,ls0),mu=Math.max(0,Math.sin(decl)*Math.sin(lat*rad)+Math.cos(decl)*Math.cos(lat*rad)*Math.cos(lon0*rad-2*Math.PI*(t%SOL)/SOL));return {mu,S:solar*factor*mu};}
export function model(cfg={}){
 const c={...defaults,...cfg},w=c.weights,n=w.length;
 if(n<1||w.some(f=>!(f>0))||Math.abs(sum(w)-1)>1e-10||!(c.p>0&&c.cp>0&&c.surfaceCapacity>0&&c.dt>0)||c.deepCapacity<0||c.deepConductance<0||(c.deepCapacity===0&&c.deepConductance!==0))throw Error('invalid state params');
 const C=[c.surfaceCapacity,...w.map(f=>c.cp*f*c.p/c.gravity),...(c.deepCapacity>0?[c.deepCapacity]:[])];
 const geo=columnGeometry(c.p/100,n,{cp:c.cp,weights:w});
 const lw=c.lw==='spectral'?prepareLW(c.pcFraction*c.p/100,{pressureMbar:c.p/100,weights:w,epsSurface:c.epsSurface,dust:{vis:c.vis}}):null;
 const sw=c.sw==='q15'?prepareColumn({layers:w.map(f=>({tauVis:c.vis*f,omega:.93,g:.65}))}):null;
 const swT=w.map(f=>(1-c.greySW)**f),lwT=w.map(f=>(1-c.greyAbs)**f);
 function getSW(S,mu){
   if(S===0)return {surfaceAbsorbed:0,layerAbsorbed:Array(n).fill(0),reflected:0};
   if(sw){
      // Q15 prior validation only supports >=0.01; record rather than invent a hidden solar floor.
      // Its implementation computes positive mu; test the tiny-ray region separately.
      return sw.prepareRay(mu)({S,albedoDirect:c.albedo,albedoDiffuse:c.albedo});
   }
   let down=Array(n+1);down[n]=S;
   for(let i=n-1;i>=0;i--)down[i]=swT[i]*down[i+1];
   const up=[c.albedo*down[0]];
   for(let i=0;i<n;i++)up.push(swT[i]*up[i]);
   return {surfaceAbsorbed:down[0]-up[0],layerAbsorbed:w.map((_,i)=>(1-swT[i])*(down[i+1]+up[i])),reflected:up[n]};
 }
 function getLW(T){
   if(lw)return lw.evaluate(T[0],T.slice(1,n+1));
   const B=T.slice(1,n+1).map(t=>SIGMA*t**4),d=Array(n+1).fill(0),u=Array(n+1);
   for(let i=n-1;i>=0;i--)d[i]=lwT[i]*d[i+1]+(1-lwT[i])*B[i];
   u[0]=c.epsSurface*SIGMA*T[0]**4+(1-c.epsSurface)*d[0];
   for(let i=0;i<n;i++)u[i+1]=lwT[i]*u[i]+(1-lwT[i])*B[i];
   return {netLWsurface:d[0]-u[0],netLWlayers:w.map((_,i)=>(1-lwT[i])*(u[i]+d[i+1]-2*B[i])),olr:u[n],downLW:d,domain:{pClamped:false,temperatureClamped:false}};
 }
 function tendency(T,S,mu){
   const a=getSW(S,mu),b=getLW(T);
   const v=[a.surfaceAbsorbed+b.netLWsurface,...a.layerAbsorbed.map((x,i)=>x+b.netLWlayers[i])];
   const H=c.sensible*(T[0]-T[1]);v[0]-=H;v[1]+=H;
   let ground=0;
   if(c.deepCapacity>0){ground=c.deepConductance*(T[0]-T[n+1]);v[0]-=ground;v.push(ground);}
   return {v,inc:S,swGround:a.surfaceAbsorbed,swAir:a.layerAbsorbed,reflected:a.reflected,olr:b.olr,sky:b.downLW[0],H,ground,domain:b.domain,residual:sum(v)-(S-a.reflected-b.olr)};
 }
 function run(initial,start,end,lat,lon,ls0,callback){
   let T=initial.slice(),t=start,ledger={incident:0,swGround:0,swAir:Array(n).fill(0),reflected:0,olr:0,H:0,ground:0,convective:0},maxFluxResidual=0,steps=0,clamped=0,nearHorizon=0,nearEnergy=0,TsMin=Math.min(...T),TsMax=Math.max(...T);
   if(initial.length!==C.length||T.some(x=>x<=0||!Number.isFinite(x))||end<start)throw Error('invalid initial');
   while(t<end){
     let dt=Math.min(c.dt,end-t),sun=geometry(t+dt/2,lat,lon,ls0,c.solar),f=tendency(T,sun.S,sun.mu);
     let next=T.map((x,i)=>x+dt*f.v[i]/C[i]);
     if(next.some(x=>x<=0||!Number.isFinite(x)))throw Error('nonpositive finite reservoir');
     if(c.convection&&n>1){
       let adj=convectiveAdjustment(next.slice(1,n+1),geo,{cp:c.cp});
       ledger.convective+=adj.deltaJm2;
       next.splice(1,n,...adj.T);
     }
     ledger.incident+=dt*f.inc;ledger.swGround+=dt*f.swGround;ledger.swAir=ledger.swAir.map((x,i)=>x+dt*f.swAir[i]);ledger.reflected+=dt*f.reflected;ledger.olr+=dt*f.olr;ledger.H+=dt*f.H;ledger.ground+=dt*f.ground;
     maxFluxResidual=Math.max(maxFluxResidual,Math.abs(f.residual));clamped+=Number(f.domain.pClamped||f.domain.temperatureClamped);
     if(sun.mu>0&&sun.mu<.05){nearHorizon++;nearEnergy+=dt*sun.S;}
     T=next;t+=dt;steps++;TsMin=Math.min(TsMin,...T);TsMax=Math.max(TsMax,...T);
     if(callback)callback(t,T,f);
   }
   const storage=sum(T.map((x,i)=>C[i]*(x-initial[i]))),expected=ledger.incident-ledger.reflected-ledger.olr;
   return {T,steps,ledger,storage,residual:storage-expected,maxFluxResidual,clamped,nearHorizon,nearEnergy,TsMin,TsMax};
 }
 return {c,C,n,tendency,run};
}
