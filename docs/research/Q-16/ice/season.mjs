/* Q16: conditional finite frost column, prescribed surface flux and frost
 * temperature, no global atmosphere, no new mass. SI per square metre.
 * Finite-volume conduction (insulated bottom), then local enthalpy phase clamp.
 * Gas at Tf is the reference phase; stored E = sensible relative Tf - L*mCO2.
 */
export const SOL=88775,TF=148,L=590000,CP=1000,SIG=5.670374419e-8,G=3.71;
const sum=a=>a.reduce((s,x)=>s+x,0),positive=x=>Number.isFinite(x)&&x>0;
const groundLayers=[.1,.2,.4,.8,1.6,3.2];
export const materials={
 co2Compact:{rho:1560,k:.6,cp:CP}, // cited 150K compact CO2
 co2Porous:{rho:600,k:.06,cp:CP}, // k sensitivity (not measured in Mars snow)
 waterIce:{rho:928,k:3.4,cp:1300}, // Kieffer 2007, 150K
 regolith:{rho:1000,k:.04,cp:1000} // Q11 lower conductivity scale, comparison only
};
export function skin({rho,k,cp},period){if(![rho,k,cp,period].every(positive))throw RangeError('thermal properties');return Math.sqrt(k/(rho*cp)*period/Math.PI);}
export function veneer({h2oKg,area=1,solidFraction=.5,k=.02,netBareW=10,eps=.89,pPa=610,grainDiameterM=.0004}){
 if(!(Number.isFinite(h2oKg)&&h2oKg>=0&&area>0&&area<=1&&solidFraction>0&&solidFraction<=1&&positive(k)&&Number.isFinite(netBareW)&&eps>0&&eps<=1&&positive(pPa)&&positive(grainDiameterM)))throw RangeError('veneer input');
 const d=h2oKg/(917*solidFraction*area),R=d/k,qin=eps*SIG*TF**4+netBareW;
 if(qin<0)throw RangeError('negative radiative input');
 let T=TF;
 if(R){let lo=60,hi=300;for(let i=0;i<70;i++){let x=(lo+hi)/2;if(qin-eps*SIG*x**4>(x-TF)/R)lo=x;else hi=x;}T=(lo+hi)/2;}
 const heatFront=qin-eps*SIG*T**4,eta=1e-5*(TF/180)**.7,Rgas=8.314462618/.0440095,rhog=pPa/(Rgas*TF),
  lambda=eta/pPa*Math.sqrt(Math.PI*Rgas*TF/2),phi=1-solidFraction,
  perm=solidFraction===1?0:grainDiameterM**2*phi**3/(180*solidFraction**2);
 const j=Math.max(0,heatFront)/L,flow=j/rhog,pressure10Threshold=eta*d*flow/10,
  // compressible isothermal Darcy: j=k*(p_int^2-p_air^2)/(2 eta Rsp T d)
  dp=perm>0?Math.sqrt(pPa*pPa+2*eta*Rgas*TF*d*j/perm)-pPa:null;
 return {h2oKg,area,thicknessM:d,thermalR:R,outerK:T,heatFront,areaMeanFluxChangeW:area*(heatFront-netBareW),latentIfAllWaterSublimatesJ:h2oKg*2.834e6,co2EquivalentKg:h2oKg*2.834e6/L,gas:{permeabilityIllustrative:perm,meanFreePathM:lambda,KnGrain:lambda/grainDiameterM,pressure10Threshold,deltaP_DarcyIfOpen:dp,deltaTfKApprox:dp===null?null:8.314462618*TF**2/(.0440095*L)*Math.log1p(dp/pPa)}};
}
const cell=(m,mat,T)=>({mass:m,mat,E:m*mat.cp*(T-TF)});
function geometry(c){const dz=c.mass/c.mat.rho;return {dz,C:c.mass*c.mat.cp,k:c.mat.k};}
function conduction(cells,dt,nIce){
 const v=cells.map(geometry),n=v.length,old=cells.map(q=>q.E),active=Array(n).fill(false);
 const Ktop=2*v[0].k/v[0].dz,K=v.slice(1).map((w,j)=>1/(v[j].dz/(2*v[j].k)+w.dz/(2*w.k)));
 const flux=(u,j)=>(j?K[j-1]*(u[j-1]-u[j]):-Ktop*u[j])+(j<n-1?K[j]*(u[j+1]-u[j]):0);
 let u,phase;
 for(let it=0;it<2*n+2;it++){
  const a=Array(n).fill(0),b=a.slice(),c=a.slice(),y=a.slice();
  for(let j=0;j<n;j++){if(active[j]){b[j]=1;continue;}
   const left=j?K[j-1]:Ktop,right=K[j]??0;a[j]=j?-left:0;b[j]=v[j].C/dt+left+right;c[j]=-right;y[j]=old[j]/dt;}
  for(let j=1;j<n;j++){let r=a[j]/b[j-1];b[j]-=r*c[j-1];y[j]-=r*y[j-1];}
  u=Array(n);for(let j=n-1;j>=0;j--)u[j]=(y[j]-(j<n-1?c[j]*u[j+1]:0))/b[j];
  phase=u.map((x,j)=>active[j]?old[j]+dt*flux(u,j):0);
  let changed=false;
  for(let j=0;j<nIce;j++){if(!active[j]&&u[j]>1e-10){active[j]=true;changed=true;}else if(active[j]&&phase[j]< -1e-5){active[j]=false;changed=true;}}
  if(!changed){
   cells.forEach((q,j)=>q.E=v[j].C*u[j]);
   const qtop=Ktop*u[0],err=sum(cells.map(q=>q.E))-sum(old)+sum(phase)+qtop*dt;
   if(Math.abs(err)>1e-5*Math.max(1,Math.abs(qtop*dt),sum(phase)))throw Error('conduction phase energy');
   return {qtop,err,phase};
  }
 }
 throw Error('conduction phase clamp not converged');
}
// Implicit conduction with an active-set phase constraint T<=Tf. The top boundary and all vented
// pore CO2 are at a constant prescribed frost point, not dynamically p(T).
export function initial({co2Kg=400,gasKg=200,ground='waterIce',groundK=170,groundProfileDepth=.4,frost='co2Compact',nFrost=8,mode='resolved'}={}){
 if(!(co2Kg>0&&gasKg>=0&&Number.isInteger(nFrost)&&nFrost>0&&materials[ground]&&materials[frost]&&Number.isFinite(groundK)&&groundK>=TF&&positive(groundProfileDepth)))throw RangeError('initial finite state');
 const mat=materials[frost],g=materials[ground];
 const ice=mode==='lumped'?[]:Array.from({length:nFrost},()=>cell(co2Kg/nFrost,mat,TF));
 let z=0;const thermalGround=groundLayers.map(d=>{const mid=z+d/2;z+=d;return cell(d*g.rho,g,TF+(groundK-TF)*(-Math.expm1(-mid/groundProfileDepth)));});
 return {co2Kg,gasKg,mode,material:mat,ice,ground:thermalGround,day:0,energyIn:0,conductedTop:0,basalGas:0,surfaceGas:0,maxResidual:0,maxMassErr:0,stopped:null};
}
export function energy(s){return sum(s.ice.map(c=>c.E))+sum(s.ground.map(c=>c.E))-L*s.co2Kg;}
const near=(x,y)=>Math.abs(x-y)<1e-9*Math.max(1,Math.abs(x),Math.abs(y));
export function step(s,{dt=SOL/4,netBareW,film=null}){
 if(!positive(dt)||!Number.isFinite(netBareW)||s.stopped)throw RangeError('step');
 const E0=energy(s),M0=s.co2Kg+s.gasKg;
 // Merge vanishing frost cells conservatively before solving for the moving geometry.
 for(let j=s.ice.length-1;j>=0;j--)if(s.ice[j].mass<.01&&s.ice.length>1){let k=j?s.ice[j-1]:s.ice[j+1];k.mass+=s.ice[j].mass;k.E+=s.ice[j].E;s.ice.splice(j,1);}
 const cells=[...s.ice,...s.ground],cond=conduction(cells,dt,s.ice.length);
 let subInternal=0,overflow=0;
 // An open, permeable frost cannot hold T>Tf. The active set diverts heat
 // at each constrained cell into phase before evaluating flux to surface.
 for(let j=0;j<s.ice.length;j++){const c=s.ice[j],q=cond.phase[j];if(q>0){const d=Math.min(c.mass,q/L);c.mass-=d;subInternal+=d;overflow+=q-L*d;}}
 s.ice=s.ice.filter(c=>c.mass>1e-12);
 // Exhausted boundary cell: allocate residual to nearest basal existing frost,
 // conserving the sensible+latent enthalpy. No warm solid above Tf.
 while(overflow>1e-7&&s.ice.length){const c=s.ice.at(-1),spec=c.E/c.mass,d=Math.min(c.mass,overflow/(L-spec));c.mass-=d;c.E-=spec*d;subInternal+=d;overflow-=(L-spec)*d;if(c.mass<1e-12)s.ice.pop();}
 if(overflow>0)s.ground[0].E+=overflow;
 s.co2Kg-=subInternal;s.gasKg+=subInternal;s.basalGas+=subInternal;
 const f=film?veneer({...film,netBareW}):null;
 const net=f?netBareW+f.areaMeanFluxChangeW:netBareW;
 const phaseJ=(net+cond.qtop)*dt;
 let rest=phaseJ,subSurface=0;
 if(phaseJ>=0){
  if(s.mode==='lumped'){const d=Math.min(s.co2Kg,rest/L);s.co2Kg-=d;s.gasKg+=d;subSurface=d;rest-=L*d;}
  else while(rest>1e-7&&s.ice.length){const c=s.ice[0],spec=c.E/c.mass,d=Math.min(c.mass,rest/(L-spec));c.mass-=d;c.E-=spec*d;rest-=(L-spec)*d;s.co2Kg-=d;s.gasKg+=d;subSurface+=d;if(c.mass<1e-12)s.ice.shift();}
 }else{
  const d=Math.min(s.gasKg,-rest/L);s.gasKg-=d;s.co2Kg+=d;rest+=L*d;subSurface=-d;
  if(s.mode!=='lumped'){if(s.ice.length)s.ice[0].mass+=d;else s.ice.push(cell(d,s.material,TF));}
 }
 // No unbounded phase: if finite frost/gas runs out, deliver residual to finite
 // ground as sensible energy, stop; no extension of fixed-Tf approximation.
 if(Math.abs(rest)>1e-6||s.co2Kg<1e-8){s.ground[0].E+=rest;s.stopped=s.co2Kg<1e-8?'no CO2 frost remaining':'no gas remaining for condensation';}
 s.surfaceGas+=subSurface;s.day+=dt/SOL;s.energyIn+=net*dt;s.conductedTop+=cond.qtop*dt;
 const er=energy(s)-E0-net*dt,me=s.co2Kg+s.gasKg-M0;
 s.maxResidual=Math.max(s.maxResidual,Math.abs(er));s.maxMassErr=Math.max(s.maxMassErr,Math.abs(me));
 if(!near(energy(s)-E0,net*dt)||!near(s.co2Kg+s.gasKg,M0)||s.ice.some(c=>c.E>1e-6)||s.co2Kg< -1e-8||s.gasKg< -1e-8||(s.mode!=='lumped'&&!near(s.co2Kg,sum(s.ice.map(c=>c.mass)))))throw Error('phase/energy ledger');
 return {day:s.day,co2Kg:s.co2Kg,gasKg:s.gasKg,subInternal,subSurface,qtop:cond.qtop,net,er,me,filmK:f?.outerK??null,stopped:s.stopped};
}
export function experiment(opts,{winter=30,spring=60,winterW=-10,springW=15,dt=SOL/4,film=null}={}){
 const s=initial(opts),E0=energy(s),M0=s.co2Kg+s.gasKg,history=[{day:0,co2Kg:s.co2Kg}];
 let max=s.co2Kg,win=null;
 for(let j=0;j<Math.round((winter+spring)*SOL/dt)&&!s.stopped;j++){
  const w=s.day<winter-1e-10?winterW:springW,res=step(s,{dt,netBareW:w,film});
  max=Math.max(max,s.co2Kg);
  if(win===null&&s.day>=winter-1e-10)win=s.co2Kg;
  if((j+1)%(Math.round(SOL/dt)*5)===0||s.stopped)history.push(res);
 }
 return {opts,winterEndKg:win,peakKg:max,finalKg:s.co2Kg,gasKg:s.gasKg,basalGasKg:s.basalGas,surfaceGasKg:s.surfaceGas,conductedTopJ:s.conductedTop,externalJ:s.energyIn,maxResidual:s.maxResidual,maxMassErr:s.maxMassErr,closedEnergyJ:energy(s)-E0-s.energyIn,closedMassKg:s.co2Kg+s.gasKg-M0,stopped:s.stopped,history};
}
