/** Q19 finite reversible water tracer, one imposed atmospheric/skin boundary.
 * Gas amount in kg per model footprint, dry gas mass independent of pressure forcing.
 * References: Murphy & Koop 2005, Savijarvi & Harri 2021 weak Freundlich branch.
 */
export const R=8.31446261815324,MW=.01801528,MD=.04334,G=3.71,SOL=88775,LV=2.834e6,TR=200,CPV=1850,CPI=1600,CPA=1600;
export const material={
 J97:{As:100000,K0:15.7e-9,epsK:2573.9,nu:.48},
 ZQ97:{As:17000,K0:7.54e-9,epsK:2697.2,nu:.4734}
};
export function psIce(T){if(T<110||T>273.16||!Number.isFinite(T))return null;return Math.exp(9.550426-5723.265/T+3.53068*Math.log(T)-.00728332*T);}
export function psLiquid(T){if(T<123||T>332||!Number.isFinite(T))return null;return Math.exp(54.842763-6763.22/T-4.210*Math.log(T)+.000367*T+Math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*Math.log(T)+.014025*T));}
export function partial(P,W,D){if(!(P>0&&D>0&&W>=0&&Number.isFinite(W)))throw Error('invalid gas parcel');const y=W/MW/(D/MD);return P*y/(1+y);}
export function vaporFor(P,p,D){if(!(p>=0&&P>p&&D>0))throw Error('invalid partial pressure');return D*(MW/MD)*p/(P-p);}
export function eqAds(mat,p,T){
 const m=material[mat];if(!m||!(p>=0&&Number.isFinite(p)&&T>=110&&T<=332))throw Error('weak-sorption branch out of pressure/temperature computational domain');
 const sat=psIce(T),cap=m.As*2.84e-7,x=Math.min(p,sat??p,10)*m.K0*Math.exp(m.epsK/T);
 return {q:cap*Math.min(1,x)**m.nu,x,cap,frostLimited:sat!==null&&p>sat,monolayerLimited:x>1,pressureGuardLimited:p>=10,withinPhoenixRange:p>=.04&&p<=.5};
}
export function init({P,air,skin,p},{height=100,ratio=10,capGas=.01,contrast=1,dryDepth=.01,dryDensity=1500,mat='J97',opening='eq'}){
 if(!(P>p&&p>0&&p<100&&air>=110&&air<=332&&skin>=110&&skin<=332&&height>0&&ratio>=0&&capGas>0&&contrast>0&&dryDepth>=0&&dryDensity>0))throw Error('invalid opening');
 const D=(P-p)*MD*height/(R*air),W=p*MW*height/(R*air),Dmax=(P-p)/G;
 // One equivalent model m²; entire initial idealized two-box dry column must fit the pressure column.
 if(D>=Dmax||W>capGas)return null;
 const DbBase=Math.max(0,Math.min(D*ratio,Dmax-D,Math.max(0,capGas-W)*D/W));
 const B=DbBase*W/D,Db=DbBase/contrast;
 if(D+Db>Dmax*(1+1e-12))return null; // same partner water, constrained contrast changes dry mass.
 const mDry=dryDepth*dryDensity,S=opening==='dry'?0:mDry*eqAds(mat,p,skin).q,F=0;
 return {P,air,skin,D,Db,W,B,S,F,mDry,mat,M0:W+B+S+F,height0:height,partnerHeight0:Db>0?Db*R*air/((P-p)*MD):0,vaporInitial:W+B,adsInitial:S};
}
export function exchange(s,dt,tau){
 if(s.Db===0||tau===Infinity)return 0;
 if(!(dt>0&&Number.isFinite(dt)&&tau>=0))throw Error('invalid exchange');
 const Wbar=(s.W+s.B)*s.D/(s.D+s.Db),f=tau===0?1:-Math.expm1(-dt/tau),dm=(Wbar-s.W)*f;
 s.W+=dm;s.B-=dm;return dm;
}
// Local coupled equilibrium root; no implicit pumping and no unavailable frost.
function phaseStep(s,P,Ts,dt,opt){
 const M=s.W+s.S+s.F,S0=s.S,F0=s.F,W0=s.W,active=opt.sorb,fr=opt.frost;
 const alpha=active?(opt.tauAds===0?1:-Math.expm1(-dt/opt.tauAds)):0;
 const calc=W=>active?S0+alpha*(s.mDry*eqAds(s.mat,partial(P,W,s.D),Ts).q-S0):S0;
 let W;
 // If frost inactive, preserve its locked finite inventory. Otherwise it may exchange.
 const mobileM=M-(fr?0:F0);
 let lo=0,hi=Math.max(0,mobileM);
 if(!active)W=Math.max(0,mobileM-S0);
 else{for(let i=0;i<48;i++){const mid=(lo+hi)/2;if(mid+calc(mid)>mobileM)hi=mid;else lo=mid;}W=(lo+hi)/2;}
 const ps=psIce(Ts),iceAboveTriple=Ts>273.16,Wsat=ps===null||ps>=P?Infinity:vaporFor(P,ps,s.D);
 if(fr&&W>Wsat)W=Wsat;
 let S=calc(W),F=fr?Math.max(0,mobileM-W-S):F0;
 if(fr&&W<Wsat&&F<1e-13*Math.max(1,mobileM))F=0;
 // Eliminate numerical residual in gas only; no clipping or change in total.
 W=M-S-F;
 if(W<0&&W>-1e-14*Math.max(1,M)){W=0;S=M-F;}if(!(W>=0&&S>=0&&F>=0)||!Number.isFinite(W+S+F))throw Error('negative phase');
 const p=partial(P,W,s.D),valid=eqAds(s.mat,p,Ts);s.W=W;s.S=S;s.F=F;
 return {dW:W-W0,dS:S-S0,dF:F-F0,p,valid,iceAboveTriple,frostReleasedAboveTriple:iceAboveTriple?Math.max(0,F0-F):0,rhIce:ps===null?null:100*p/ps,rhLiquid:psLiquid(Ts)===null?null:100*p/psLiquid(Ts)};
}
// Tracer sensible and latent enthalpy: gas Lv above reference ice; ads Lv-Hs.
// No measured dry-ground energy; cp's are explicit order-of-magnitude tracer ledger constants.
export function Hads(mat){return R*material[mat].epsK/MW;}
export function enth(s){return(s.W+s.B)*(LV+CPV*(s.air-TR))+s.S*(LV-Hads(s.mat)+CPA*(s.skin-TR))+s.F*CPI*(s.skin-TR);}
function tOverPIntegral(P0,P1,T0,T1){
 // Gauss-Legendre on straight prescribed P,T segment, no fit.
 const z=.5*Math.sqrt(.6),a=.5-z,b=.5+z,fp=f=>(T0+(T1-T0)*f)/(P0+(P1-P0)*f);
 return (P1-P0)*(5/18*fp(a)+4/9*fp(.5)+5/18*fp(b));
}
export function step(s,{P,air,skin,wind},dt,opt){
 if(!(P>0&&air>=110&&air<=332&&skin>=110&&skin<=332&&dt>0))throw Error('invalid measured boundary');
 const oldH=enth(s),oldM=s.W+s.B+s.S+s.F,oldAir=s.air,oldSkin=s.skin,oldGas=s.W+s.B,Hs=Hads(s.mat);
 const int=tOverPIntegral(s.P,P,s.air,air),workVdPwater=(oldGas/MW)*R*int,workVdPDry=((s.D+s.Db)/MD)*R*int;
 const sensibleFixed=oldGas*CPV*(air-oldAir)+(s.S*CPA+s.F*CPI)*(skin-oldSkin);
 s.P=P;s.air=air;s.skin=skin;
 let tau=opt.tauMix,usedFallback=false;
 if(opt.fetch){if(Number.isFinite(wind)&&wind>=0)tau=wind===0?Infinity:opt.fetch/wind;else{tau=opt.tauMix;usedFallback=true;}}
 let dTrans=0;if(opt.transport)dTrans=exchange(s,dt,tau);
 const z=phaseStep(s,P,skin,dt,opt),sensPhase=z.dS*(CPA*(skin-TR)-CPV*(air-TR))+z.dF*(CPI*(skin-TR)-CPV*(air-TR)),
 latentF=LV*z.dF,latentS=Hs*z.dS,dH=enth(s)-oldH,signedExternalHeat=sensibleFixed+sensPhase-latentF-latentS-workVdPwater;
 // Imposed reversible-equivalent tracer heat requirement, not simulated radiative atmosphere/ground.
 const energyResidual=dH-(sensibleFixed+sensPhase-latentF-latentS),massResidual=(s.W+s.B+s.S+s.F)-oldM;
 const workByGasWater=oldGas/MW*R*(air-oldAir)-workVdPwater+z.dW/MW*R*air;
 return {...z,dTrans,latentF,latentS,sensibleFixed,sensPhase,dH,signedExternalHeat,workVdPwater,workVdPDry,workByGasWater,energyResidual,massResidual,usedFallback,
 dryColumnRatio:(s.D+s.Db)*G/Math.max(1e-6,P-z.p),vmrPpm:z.p/P*1e6,volumeA:(s.D/MD+s.W/MW)*R*air/P};
}
