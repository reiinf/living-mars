// Q13 physically sourced non-gray diagnostic; replaces (never adds to) Q12 gray LW.
// Units K, mbar, cm^-1, cm²/molecule, W/m². Optics temperature+pressure interpolated within derived table.
import fs from 'node:fs';
const table=JSON.parse(fs.readFileSync(new URL('./opacity.json',import.meta.url)));
export const SIGMA=5.670374419e-8, NA=6.02214076e23,G=3.71;
const H=6.62607015e-34,C=299792458,K=1.380649e-23,log10=Math.log(10);
const {temperatureK:TT,pressureMbar:PP,bands:sourceBands,logCrossSectionCm2:tab}=table, sum=a=>a.reduce((z,v)=>z+v,0);
const check=(x,a,b,k)=>{if(!Number.isFinite(x)||x<a||x>b)throw RangeError(k);return x;};
const dims=[...sourceBands,{lo:sourceBands.at(-1).hi,hi:null,n:1,w:[1]}];
const GX=[-.9602898564975363,-.7966664774136267,-.5255324099163290,-.1834346424956498,.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363];
const GW=[.1012285362903763,.2223810344533745,.3137066458778873,.3626837833783620,.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763];
export function planckDensity(nu,T){if(T===0||nu===0)return 0;const m=nu*100,x=H*C*m/(K*T);return x>700?0:Math.PI*2*H*C*C*m**3*100/Math.expm1(x);}
function frac(T){if(T===0)return dims.map((_,i)=>i?0:1);let a=dims.slice(0,-1).map(({lo,hi})=>{const m=(lo+hi)/2,h=(hi-lo)/2;return h*sum(GX.map((x,i)=>GW[i]*planckDensity(m+h*x,T)))/ (SIGMA*T**4);});const s=sum(a);if(s>1){a=a.map(v=>v/s);a.push(0);}else a.push(1-s);return a;}
const FT=Array.from({length:501},(_,T)=>frac(T));
function planck(T){check(T,0,500,'K');const i=Math.min(499,Math.floor(T)),f=T-i,F=SIGMA*T**4,dF=4*SIGMA*T**3,fa=FT[i],fb=FT[i+1];
 return {B:fa.map((a,j)=>F*(a+f*(fb[j]-a))),dB:fa.map((a,j)=>dF*(a+f*(fb[j]-a))+F*(fb[j]-a))};}
export function planckBands(T){return planck(T).B;}
export function dustAbsRatio(nu){const l=nu>0?10000/nu:Infinity;
 // Madeleine et al 2011 Table 2, Wolff optical case 2; referenced to visible 0.67 micron extinction.
 if(l>=5&&l<11.5)return .382*(1-.348);if(l>=11.5&&l<20)return .175*(1-.285);if(l>=20&&l<=200)return .120*(1-.0941);return 0;}
export function iceAbsRatio(nu){const l=nu>0?10000/nu:Infinity;
 // Hinson & Wilson 2004 Table1 4 µm spheres: same visible reference Qext=2.5.
 if(l>=5&&l<11.6)return 1.313*(1-.484)/2.5;if(l>=11.6&&l<20)return 1.691*(1-.516)/2.5;if(l>=20&&l<=100)return .372*(1-.437)/2.5;return 0;}
const range=(arr,x)=>{const a=Math.max(arr[0],Math.min(x,arr.at(-1)));let i=0;while(i<arr.length-2&&a>arr[i+1])i++;return {i,a};};
function mixWeights(n,w){w=w??Array(n).fill(1/n);if(w.length!==n||w.some(x=>x<0||!Number.isFinite(x))||Math.abs(sum(w)-1)>1e-10)throw Error('layer weights');return w.slice();}
function visible(spec){if(!spec)return 0;return check(spec.vis??(spec.tau93!==undefined?2.6*spec.tau93:0),0,100,'visible column extinction');}
const groups=[];let ki=0;
dims.forEach((b,j)=>{const nu=b.hi===null?b.lo+100:(b.lo+b.hi)/2,gas=b.lo>=400&&b.hi!==null&&b.hi<=1800;
 for(let k=0;k<b.n;k++)groups.push({band:j,w:b.w[k],ki:gas?ki++:-1,dust:dustAbsRatio(nu),ice:iceAbsRatio(nu)});});
const z=n=>new Float64Array(n);
function tempCoord(T){const {i,a}=range(TT,T);return {i,t:(a-TT[i])/(TT[i+1]-TT[i]),diff:T>=TT[0]&&T<=TT.at(-1)?1/(TT[i+1]-TT[i]):0};}
export function prepareLW(pc,{pressureMbar=pc/.955,weights,meanMolarMass=.0434,dust,cloud,epsSurface=.98,diffusivity=1.66,mu,n=weights?.length??2,opacityTemperatures}={}){
 check(pc,0,5000,'pCO2');check(pressureMbar,pc,5000,'total pressure mbar');check(epsSurface,.01,1,'surface emissivity');check(meanMolarMass,.01,.1,'kg/mol');const angular=mu===undefined?check(diffusivity,1,4,'diffusivity'):1/check(mu,.05,1,'direction cosine');
 const w=mixWeights(n,weights),wd=mixWeights(n,dust?.weights??w),wc=mixWeights(n,cloud?.weights??w),dvis=visible(dust),cvis=visible(cloud);
 let pbottom=pressureMbar;const moleX=pressureMbar?pc/pressureMbar:0,colN=pc*100/G/meanMolarMass*NA/1e4;
 const layers=w.map((f,i)=>{
 const mid=pbottom-.5*pressureMbar*f;pbottom-=pressureMbar*f;
 // Table uses 95% CO2 self widths, 5% air. For actual CO2-dominant compositions, conditional effective
 // pressure is adjusted by representative gamma_air/gamma_self=.75; unresolved line-specific mixture.
 const pr=mid*(moleX+(1-moleX)*.75)/(.95+.05*.75);
 const {i:j,a}=range(PP,pr),h=Math.log(a/PP[j])/Math.log(PP[j+1]/PP[j]);
 const opacity=TT.map((_,t)=>tab[t][j].map((x,k)=>x+h*(tab[t][j+1][k]-x)));
 return {N:colN*f,pr,opacity,d:dvis*wd[i],c:cvis*wc[i]};});
 // Optional exact band-resolved Planck evaluation with fixed opening opacity.
 // The conservative flux network is algebraically summed over k-points once.
 // This is an explicit optical lag, not a broadband gray collapse.
 let frozen=null;
 if(opacityTemperatures!==undefined){
 if(opacityTemperatures.length!==n)throw Error('opening opacity temperatures');
 opacityTemperatures.forEach(t=>check(t,0,500,'opening K'));
 const m=n+1,coords=opacityTemperatures.map(tempCoord);
 frozen=dims.map(()=>({u:Array.from({length:m},()=>z(m)),d:Array.from({length:m},()=>z(m)),net:Array.from({length:m},()=>z(m))}));
 for(const group of groups){
 const tr=layers.map((l,i)=>{let tau=l.d*group.dust+l.c*group.ice;
 if(group.ki>=0&&l.N>0){const {i:j,t}=coords[i],a=l.opacity[j][group.ki],d=l.opacity[j+1][group.ki]-a;tau+=l.N*10**(a+t*d);}
 return Math.exp(-angular*tau);});
 const r=frozen[group.band];
 for(let j=0;j<m;j++){
 const B=z(m);B[j]=group.w;const dl=z(m),ul=z(m);
 for(let i=n-1;i>=0;i--)dl[i]=tr[i]*dl[i+1]+(1-tr[i])*B[i+1];
 ul[0]=epsSurface*B[0]+(1-epsSurface)*dl[0];
 for(let i=0;i<n;i++)ul[i+1]=tr[i]*ul[i]+(1-tr[i])*B[i+1];
 r.net[0][j]+=dl[0]-ul[0];
 for(let i=0;i<n;i++)r.net[i+1][j]+=ul[i]+dl[i+1]-ul[i+1]-dl[i];
 for(let i=0;i<m;i++){r.u[i][j]+=ul[i];r.d[i][j]+=dl[i];}
 }
 }
 }
 const dot=(x,y)=>{let v=0;for(let i=0;i<x.length;i++)v+=x[i]*y[i];return v;};
 function calcFrozen(Ts,Tlayers,wJac){
 const tp=[Ts,...Tlayers],m=n+1; if(tp.length!==m)throw Error('temperature layers');
 const key=tp.join(',');if(lastKey===key&&last&&(!wJac||last.jacobian))return last;
 const P=tp.map(planck),net=z(m),upAll=z(m),downAll=z(m),jac=wJac?Array.from({length:m},()=>z(m)):null,spectral=[];
 for(let b=0;b<dims.length;b++){
 const f=frozen[b],B=P.map(v=>v.B[b]),dB=P.map(v=>v.dB[b]),nb=f.net.map(a=>dot(a,B));
 for(let i=0;i<m;i++){net[i]+=nb[i];upAll[i]+=dot(f.u[i],B);downAll[i]+=dot(f.d[i],B);
 if(wJac)for(let j=0;j<m;j++)jac[i][j]+=f.net[i][j]*dB[j];}
 spectral.push({lo:dims[b].lo,hi:dims[b].hi,olr:dot(f.u[n],B),downSurface:dot(f.d[0],B),netSurface:nb[0],netLayers:nb.slice(1)});
 }
 const olr=upAll[n],result={netLWsurface:net[0],netLWlayers:Array.from(net.slice(1)),olr,upLW:Array.from(upAll),downLW:Array.from(downAll),bands:spectral,residual:sum(Array.from(net))+olr,domain:{pClamped:layers.some(v=>pc>0&&(v.pr<PP[0]||v.pr>PP.at(-1))),temperatureClamped:opacityTemperatures.some(t=>t<TT[0]||t>TT.at(-1)),unmodelledCO2Wavenumbers:'0–400 and 1800+ cm^-1 transparent sensitivity',angular,gasModel:'HITRAN Voigt compact rank samples; no CIA or line mixing',openingOpacityTemperatures:opacityTemperatures.slice(),opticalLag:true},...(wJac?{jacobian:jac.map(v=>Array.from(v))}:{})};
 lastKey=key;last=result;return result;
 }

 let lastKey='',last;
 function calculate(Ts,Tlayers,wJac=false){
 if(frozen)return calcFrozen(Ts,Tlayers,wJac);
 if(Tlayers.length!==n)throw Error('temperature layers');const temp=[Ts,...Tlayers]; temp.forEach(t=>check(t,0,500,'K'));
 const key=temp.join(',');
 if(lastKey===key&&last&&(!wJac||last.jacobian))return last;
 const P=temp.map(planck),tc=Tlayers.map(tempCoord),m=n+1,
 upAll=z(m),downAll=z(m),net=z(m),jac=wJac?Array.from({length:m},()=>z(m)):null,
 spectral=dims.map(({lo,hi})=>({lo,hi,olr:0,downSurface:0,netSurface:0,netLayers:Array(n).fill(0)}));
 let pClamped=layers.some(v=>pc>0&&(v.pr<PP[0]||v.pr>PP.at(-1)));
 for(const group of groups){
 const b=group.band,B=P.map(v=>v.B[b]*group.w),dB=P.map(v=>v.dB[b]*group.w),tr=z(n),dtr=z(n);
 for(let i=0;i<n;i++){
 let tau=layers[i].d*group.dust+layers[i].c*group.ice,dtau=0;
 if(group.ki>=0&&layers[i].N>0){
 const {i:j,t,diff}=tc[i],a=layers[i].opacity[j][group.ki],d=layers[i].opacity[j+1][group.ki]-a,k=10**(a+t*d),g=layers[i].N*k;
 tau+=g;dtau=g*log10*d*diff;
 }
 tr[i]=Math.exp(-angular*tau);dtr[i]=-angular*dtau*tr[i];
 }
 const dl=z(m),ul=z(m),dD=wJac?Array.from({length:m},()=>z(m)):null,dU=wJac?Array.from({length:m},()=>z(m)):null;
 for(let i=n-1;i>=0;i--){
 dl[i]=tr[i]*dl[i+1]+(1-tr[i])*B[i+1];
 if(wJac){for(let j=0;j<m;j++)dD[i][j]=tr[i]*dD[i+1][j]+(j===i+1?dtr[i]*(dl[i+1]-B[i+1])+(1-tr[i])*dB[i+1]:0);}
 }
 ul[0]=epsSurface*B[0]+(1-epsSurface)*dl[0];
 if(wJac)for(let j=0;j<m;j++)dU[0][j]=(j===0?epsSurface*dB[0]:0)+(1-epsSurface)*dD[0][j];
 for(let i=0;i<n;i++){
 ul[i+1]=tr[i]*ul[i]+(1-tr[i])*B[i+1];
 if(wJac)for(let j=0;j<m;j++)dU[i+1][j]=tr[i]*dU[i][j]+(j===i+1?dtr[i]*(ul[i]-B[i+1])+(1-tr[i])*dB[i+1]:0);
 }
 const surf=dl[0]-ul[0];net[0]+=surf;spectral[b].netSurface+=surf;spectral[b].olr+=ul[n];spectral[b].downSurface+=dl[0];
 if(wJac)for(let j=0;j<m;j++)jac[0][j]+=dD[0][j]-dU[0][j];
 for(let i=0;i<n;i++){
 const val=ul[i]+dl[i+1]-ul[i+1]-dl[i];net[i+1]+=val;spectral[b].netLayers[i]+=val;
 if(wJac)for(let j=0;j<m;j++)jac[i+1][j]+=dU[i][j]+dD[i+1][j]-dU[i+1][j]-dD[i][j];
 }
 for(let i=0;i<m;i++){upAll[i]+=ul[i];downAll[i]+=dl[i];}
 }
 const olr=upAll[n],residual=sum(Array.from(net))+olr,result={netLWsurface:net[0],netLWlayers:Array.from(net.slice(1)),olr,upLW:Array.from(upAll),downLW:Array.from(downAll),bands:spectral,residual,domain:{pClamped,temperatureClamped:Tlayers.some(T=>T<TT[0]||T>TT.at(-1)),unmodelledCO2Wavenumbers:'0–400 and 1800+ cm^-1 transparent sensitivity',angular,gasModel:'HITRAN Voigt compact rank samples; no CIA or line mixing'},...(wJac?{jacobian:jac.map(v=>Array.from(v))}:{})};
 lastKey=key;last=result;return result;
 }
 return {evaluate:(Ts,Ta)=>calculate(Ts,Ta),evaluateWithJacobian:(Ts,Ta)=>calculate(Ts,Ta,true),jacobian:(Ts,Ta)=>calculate(Ts,Ta,true).jacobian,n};
}
export function spectralLW(Ts,Tlayers,pc,opts={}){
 return prepareLW(pc,{...opts,n:Tlayers.length}).evaluate(Ts,Tlayers);
}
export const spectralBands=dims.map(({lo,hi})=>[lo,hi]);export const opacityMetadata=table.meta;

export function prepareFrozenLW(pc,opts={}){if(!opts.opacityTemperatures)throw Error("Opening temperature required for optical lag");return prepareLW(pc,{...opts,n:opts.opacityTemperatures.length});}
