// Q15 physical material and bottom depth. Thin cells receive the parent cell's existing T;
// equal integrated C and sum(C(T-Tr)), no background heat. First cell is surface node.
import {CP,TR,L,SIG} from './radiation.mjs';
export const thickness=[.06,.06,.12,.24,.48,.96,1.92,2.88,3.84,5.76];
export function newColumn(initial,m,{inertia=100,grid=1,dt,materialDepth=.12}){
 if(!Array.isArray(initial)||initial.length!==10||initial.some(t=>!Number.isFinite(t)||t<80||t>350)||!Number.isFinite(m)||m<0||!Number.isFinite(dt)||dt<=0||!Number.isFinite(inertia)||inertia<=0||![0,1,2].includes(grid))throw Error('invalid column inputs');
 if(grid===0&&materialDepth===.03)throw Error('3 cm interface requires refined grid');
 if(![.03,.06,.12].includes(materialDepth))throw Error('material depth must align with a supported grid face');
 const dz=[],cv=[],k=[],T=[];let z=0;for(let j=0;j<10;j++){
  const n=grid===0?1:j===0?32*grid:j===1?8*grid:j===2?4*grid:j===3?2*grid:1;
  for(let l=0;l<n;l++){const d=thickness[j]/n,Im=z+d/2<materialDepth-1e-12?inertia:100;dz.push(d);cv.push(j<2?1e6:1.55e6);k.push(j<2?Im**2/1e6:800**2/1.55e6);T.push(initial[j]);z+=d;}
 }
 const C=Float64Array.from(dz,(d,j)=>d*cv[j]),K=Float64Array.from(dz.slice(1),(d,j)=>1/(dz[j]/(2*k[j])+d/(2*k[j+1]))),n=C.length,D=new Float64Array(n),r=new Float64Array(n),h=new Float64Array(n);
 for(let j=n-1;j>=1;j--){const g=K[j]??0;D[j]=C[j]/dt+K[j-1]+g-g*(r[j+1]??0);r[j]=K[j-1]/D[j];}
 return{C,K,D,r,h,T:Float64Array.from(T),m,dt,kg:K[0]*(1-r[1]),dzTop:dz[0],dh0:0};
}
// Atmospheric mass transfer at final Ts carries CP*(Ts-Tr) per kg plus phase enthalpy reference.
// The surface equation therefore uses old mass's heat capacity; open-path advection explicitly
// enters the full ledger instead of quietly adding/remove gas heat. Q15-compatible convention.
export function step(c,{solar,down,H,air,Tf,eps}){
 const {C,K,h,r,D,T,dt,m,kg}=c,n=C.length,T0=T[0];for(let j=n-1;j>=1;j--)h[j]=(C[j]/dt*T[j]+(K[j]??0)*(h[j+1]??0))/D[j];
 const A=(C[0]+CP*m)/dt+kg+H,B=(C[0]+CP*m)*T0/dt+K[0]*h[1]+solar+eps*down+H*air;
 const resid=t=>A*t+eps*SIG*t**4-B,dm0=resid(Tf)*dt/L;
 let Ts=Tf,dm=dm0; if(m+dm0<=0){dm=-m;Ts=T0;for(let k=0;k<10;k++){const a=(resid(Ts)-L*dm/dt)/(A+4*eps*SIG*Ts**3);Ts-=a;if(Math.abs(a)<1e-11)break;}}
 let dG=C[0]*(Ts-T0);T[0]=Ts;for(let j=1;j<n;j++){const t=h[j]+r[j]*T[j-1];dG+=C[j]*(t-T[j]);T[j]=t;}
 c.m=m+dm;if(c.m<0||!Number.isFinite(Ts)||Ts<80||Ts>350||c.m>10000)throw Error('phase domain: '+[c.m,Ts]);
 const lw=eps*(down-SIG*Ts**4),sens=H*(air-Ts),Qg=solar+lw+sens,dIce=CP*(c.m*(Ts-TR)-m*(T0-TR)),incomingMassH=CP*dm*(Ts-TR),residual=dG+dIce-L*dm-(Qg*dt+incomingMassH);
 return {dm,Ts,residual,dG,dIce,latent:L*dm,sensibleTransfer:incomingMassH,solar,lw,sens,cond:m+dm>0};
}
