// Q16 research-only finite conduction. All fluxes downward into frozen soil,
// J m^-2; phase mass time series prescribed, not newly predicted.
export const DAY=86400,YEAR=687*DAY,L=590000,G=3.71,AREA=4*Math.PI*3389500**2,TR=150;
const sum=a=>a.reduce((s,x)=>s+x,0),mean=a=>sum(a)/a.length;
const add=([a,b],[c,d])=>[a+c,b+d],sub=([a,b],[c,d])=>[a-c,b-d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],scale=([a,b],x)=>[a*x,b*x];
const div=([a,b],[c,d])=>{const z=c*c+d*d;return [(a*c+b*d)/z,(b*c-a*d)/z];};
const root=([a,b])=>{const r=Math.hypot(a,b);return [Math.sqrt(Math.max(0,(r+a)/2)),Math.sign(b)*Math.sqrt(Math.max(0,(r-a)/2))];};
const tanh=([a,b])=>a>20?[1,0]:(()=>{const z=Math.cosh(2*a)+Math.cos(2*b);return [Math.sinh(2*a)/z,Math.sin(2*b)/z];})();
export const absC=([a,b])=>Math.hypot(a,b);
export const phaseC=([a,b])=>Math.atan2(b,a)*180/Math.PI;
export function skin(k,cv,period){return Math.sqrt(k/cv*period/Math.PI);}
export function periodicAdmittance({k,cv,depth=0,below},lambda){
 if(!(k>0&&cv>0&&depth>=0))throw RangeError('thermal material');
 const gamma=root(scale(lambda,cv/k)),Y0=scale(gamma,k);
 if(!below)return Y0;if(depth===0)return periodicAdmittance(below,lambda);
 const Yb=periodicAdmittance(below,lambda),th=tanh(scale(gamma,depth));
 return mul(Y0,div(add(Yb,mul(Y0,th)),add(Y0,mul(Yb,th))));
}
export function discreteAdmittance(C,K,lambda){
 let y=scale(lambda,C.at(-1));for(let i=C.length-2;i>=0;i--)y=add(scale(lambda,C[i]),div(scale(y,K[i]),add([K[i],0],y)));return y;
}
// A periodic input T[n] in model Earth days. The BE symbol uses the actual
// time step; zero frequency carries zero flux. No arbitrary deep source.
export function fourier(real){const N=real.length,H=Math.floor(N/2),out=[];
 for(let k=0;k<=H;k++){let a=0,b=0,w=2*Math.PI*k/N;for(let j=0;j<N;j++){a+=real[j]*Math.cos(w*j);b-=real[j]*Math.sin(w*j);}out.push([a/N,b/N]);}return out;
}
export function replayFlux(coeff,N,admittance,dt=DAY){const H=coeff.length-1,flux=Array(N).fill(0);
 for(let k=1;k<=H;k++){const w=2*Math.PI*k/N,lambda=[(1-Math.cos(w))/dt,Math.sin(w)/dt],f=mul(coeff[k],admittance(lambda,k)),g=(N%2===0&&k===H)?1:2;
 for(let j=0;j<N;j++)flux[j]+=g*(f[0]*Math.cos(w*j)-f[1]*Math.sin(w*j));}return flux;
}
export function q15Material(north){const d=north?.24:.12,I=north?200:100,cv=1e6,k=I*I/cv,ice={cv:1.55e6,k:800**2/1.55e6};return {depth:d,k,cv,below:ice};}
export const pureWaterIce={k:3.4,cv:928*1300}; // Kieffer 2007 water ice at150K, physical endmember.
export function q15Grid(north){const m=q15Material(north),d=m.depth,ds=[d/2,d/2,d,2*d,4*d,8*d,16*d,24*d,32*d,48*d],cv=ds.map((_,j)=>j<2?m.cv:m.below.cv),k=ds.map((_,j)=>j<2?m.k:m.below.k);
 return {C:ds.map((h,j)=>h*cv[j]),K:ds.slice(1).map((_,j)=>1/(.5*ds[j]/k[j]+.5*ds[j+1]/k[j+1])),ds,cv,k};
}
export function soilCells(mat,{refine=1,bottomDepth=48}={}){
 const cells=[],d=mat.depth;let h=Math.min(.01,d/10||.01)/refine,z=0;
 function fill(to,k,cv){while(z<to-1e-12){const w=Math.min(h,to-z);cells.push({dz:w,k,cv,C:w*cv});z+=w;h*=1.24;if(h>2/refine)h=2/refine;}}
 if(d>0)fill(d,mat.k,mat.cv);
 h=Math.min(.02,Math.max(h,.002))/refine;fill(bottomDepth,mat.below.k,mat.below.cv);
 return cells;
}
export function enthalpy(cells,T){return sum(cells.map((c,i)=>c.C*(T[i]-TR)));}
export function diffuseStep(cells,old,Ts,dt){
 if(cells.length!==old.length||!cells.length)throw Error('thermal state grid');
 const n=cells.length,K=Array(n-1);for(let i=0;i<n-1;i++)K[i]=1/(cells[i].dz/(2*cells[i].k)+cells[i+1].dz/(2*cells[i+1].k));
 const top=2*cells[0].k/cells[0].dz,den=Array(n),rhs=Array(n);for(let i=0;i<n;i++){const c=cells[i],le=i?K[i-1]:top,ri=K[i]??0;den[i]=c.C/dt+le+ri;rhs[i]=c.C/dt*old[i]+(i===0?top*Ts:0);
 if(i){const f=le/den[i-1];den[i]-=f*le;rhs[i]+=f*rhs[i-1];}}
 const T=Array(n);for(let i=n-1;i>=0;i--)T[i]=(rhs[i]+(K[i]??0)*(T[i+1]??0))/den[i];
 // Direct top flux; exact mass/energy inventory accounted in independent residual.
 const q=top*(Ts-T[0]),dE=sum(T.map((t,i)=>cells[i].C*(t-old[i])));
 return {T,q,dE,residual:dE-q*dt};
}
// Frost cells ordered TOP to BOTTOM, remap by mass coordinate from base, old
// material retained exactly; new top mass at prescribed surface T; removed top
// mass exports its old sensible enthalpy. No implicit water or additional CO2.
export function remapFrost(old,mNew,Ts,cp,nf=8){const {m,T}=old;
 if(!Number.isFinite(mNew)||mNew<0||m<0||!(cp>0)||!(Number.isInteger(nf)&&nf>0))throw RangeError('frost state');
 const E0=m?cp*m*mean(T.map(x=>x-TR)):0;
 if(mNew===0)return {m:0,T:[],exchange:-E0,residual:0};
 const dm=mNew/nf,hnew=dm*cp,oldStep=m&&T.length?m/T.length:0,out=[];
 let retainedE=0,addedE=0;
 for(let j=0;j<nf;j++){
 const lo=(nf-1-j)*dm,hi=(nf-j)*dm;
 let E=0;if(oldStep>0)for(let k=0;k<T.length;k++){const a=(T.length-1-k)*oldStep,b=(T.length-k)*oldStep,overlap=Math.max(0,Math.min(hi,b)-Math.max(lo,a));E+=cp*overlap*(T[k]-TR);}
 retainedE+=E;const added=Math.max(0,hi-Math.max(lo,m));const aE=added*cp*(Ts-TR);addedE+=aE;E+=aE;out.push(TR+E/hnew);
 }
 const exchange=retainedE+addedE-E0,Enew=cp*mNew*mean(out.map(x=>x-TR));
 return {m:mNew,T:out,exchange,residual:Enew-E0-exchange};
}
export function movingStep(soil,Tg,frost,mNew,Ts,{rho,k,cp,nf=8,dt=DAY}){
 const r=remapFrost(frost,mNew,Ts,cp,nf),F=r.m>0?Array.from({length:nf},()=>({dz:r.m/rho/nf,k,cv:rho*cp,C:r.m*cp/nf})):[],z=diffuseStep([...F,...soil],[...r.T,...Tg],Ts,dt);
 const newF={m:r.m,T:z.T.slice(0,F.length)},newG=z.T.slice(F.length);
 const oldE=enthalpy(soil,Tg)+(frost.m?frost.m*cp*mean(frost.T.map(t=>t-TR)):0);
 const newE=enthalpy(soil,newG)+(newF.m?newF.m*cp*mean(newF.T.map(t=>t-TR)):0);
 return{Tg:newG,frost:newF,q:z.q,dE:newE-oldE,massSensible:r.exchange,residual:newE-oldE-r.exchange-z.q*dt,remapResidual:r.residual,groundTopK:newG[0],frostBaseK:newF.T.at(-1)??null};
}
export function replayMoving(T,m,soil,{rho,k,cp,nf=8,refine=1,cycles=10,dt=DAY}){
 let Tg=soil.map(()=>mean(T)),frost={m:m.at(-1),T:m.at(-1)>0?Array(nf).fill(T.at(-1)):[]},last,prev;
 for(let y=0;y<cycles;y++){let q=[],dE=0,massSensible=0,maxResidual=0,base=[],remap=0;
  for(let j=0;j<T.length;j++){const v=movingStep(soil,Tg,frost,m[j],T[j],{rho,k,cp,nf,dt});q.push(v.q);base.push(v.frostBaseK);dE+=v.dE;massSensible+=v.massSensible;maxResidual=Math.max(maxResidual,Math.abs(v.residual));remap=Math.max(remap,Math.abs(v.remapResidual));Tg=v.Tg;frost=v.frost;}
  prev=last;last={q,dE,massSensible,maxResidual,maxRemapResidual:remap,qNet:sum(q)*dt,base};
 }
 return {...last,maxYearFluxChange:prev?Math.max(...last.q.map((v,i)=>Math.abs(v-prev.q[i]))):null};
}
export function lumpedFlux(T,m,ground,cp=735,dt=DAY){return ground.map((q,i)=>{const j=(i+T.length-1)%T.length;return q+cp*m[j]*(T[i]-T[j])/dt;});}

export function replayQ15Ground(C,K,opening,skinT,dt=DAY){const n=C.length,den=Array(n),coef=Array(n).fill(0);
 for(let j=n-1;j>=1;j--){den[j]=C[j]/dt+K[j-1]+(K[j]??0)-(K[j]??0)*(coef[j+1]??0);coef[j]=K[j-1]/den[j];}
 let T=opening.slice(),q=[];
 for(const Ts of skinT){let h=Array(n),next=[Ts];for(let j=n-1;j>=1;j--)h[j]=(C[j]/dt*T[j]+(K[j]??0)*(h[j+1]??0))/den[j];for(let j=1;j<n;j++)next[j]=h[j]+coef[j]*next[j-1];q.push(sum(C.map((c,j)=>c*(next[j]-T[j])))/dt);T=next;}
 return{q,closing:T};
}
// A year's map is affine when m(t), Ts(t), properties and the remap rule
// are fixed. Solve its fixed point directly instead of inventing a deep
// heat source or assuming an arbitrary count of spin-up years.
function solveDense(A,b){const n=b.length,Z=A.map((row,i)=>[...row,b[i]]);for(let k=0;k<n;k++){let j=k;for(let i=k+1;i<n;i++)if(Math.abs(Z[i][k])>Math.abs(Z[j][k]))j=i;if(Math.abs(Z[j][k])<1e-12)throw Error('singular periodic thermal boundary');
 if(j!==k)[Z[j],Z[k]]=[Z[k],Z[j]];const q=Z[k][k];for(let h=k;h<=n;h++)Z[k][h]/=q;for(let i=0;i<n;i++)if(i!==k){const f=Z[i][k];for(let h=k;h<=n;h++)Z[i][h]-=f*Z[k][h];}}
 return Z.map(r=>r[n]);}
export function periodicMoving(T,m,soil,{rho,k,cp,nf=8,dt=DAY}){
 const ng=soil.length,mLast=m.at(-1),dim=ng+(mLast>0?nf:0),x0=Array(dim).fill(mean(T));if(mLast>0)x0.fill(T.at(-1),ng);
 const advance=(x,record=false)=>{let Tg=x.slice(0,ng),frost={m:mLast,T:x.slice(ng)},q=[],base=[],dE=0,massSensible=0,maxResidual=0,maxRemapResidual=0;
  for(let i=0;i<T.length;i++){const a=movingStep(soil,Tg,frost,m[i],T[i],{rho,k,cp,nf,dt});Tg=a.Tg;frost=a.frost;
   if(record){q.push(a.q);base.push(a.frostBaseK);dE+=a.dE;massSensible+=a.massSensible;maxResidual=Math.max(maxResidual,Math.abs(a.residual));maxRemapResidual=Math.max(maxRemapResidual,Math.abs(a.remapResidual));}}
  return{end:[...Tg,...frost.T],q,base,dE,massSensible,maxResidual,maxRemapResidual,qNet:sum(q)*dt};};
 const y=advance(x0).end,A=Array.from({length:dim},()=>Array(dim));
 for(let j=0;j<dim;j++){const v=x0.slice();v[j]+=1;const z=advance(v).end;for(let i=0;i<dim;i++)A[i][j]=(i===j?1:0)-(z[i]-y[i]);}
 const correction=solveDense(A,y.map((v,i)=>v-x0[i])),x=x0.map((v,i)=>v+correction[i]),out=advance(x,true);
 const maxPeriodK=Math.max(...out.end.map((v,i)=>Math.abs(v-x[i]))),next=advance(out.end,true),maxYearFluxChange=Math.max(...next.q.map((v,i)=>Math.abs(v-out.q[i])));
 if(maxPeriodK>1e-5||maxYearFluxChange>1e-5)throw Error('periodic fixed point failed');
 return{...out,maxPeriodK,maxYearFluxChange,initialK:x,maxBaseDeltaK:Math.max(...out.base.map((v,i)=>v===null?0:v-T[i]))};
}
