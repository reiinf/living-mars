/** Independent analytic and dimensional validation; SI per 1 m². No world writes or calibration. */
import assert from 'node:assert/strict';
const pos=(x,k)=>{assert(Number.isFinite(x)&&x>0,k);return x},nn=(x,k)=>{assert(Number.isFinite(x)&&x>=0,k);return x};
export const MW=.01801528,R=8.31446261815324,LF=334000,LS=2834000,SOL=88775,MY=686.9726*86400;
export function geometry({capacityJm2K,gamma=270,alpha=3.93e-8,iceKgM2,liquidKgM2=0,vaporKgM2=0,poreFraction=.4,pressureMbar,TparcelK,dryGasMolM2,period=SOL}){
 for(const [k,v] of Object.entries({capacityJm2K,gamma,alpha,poreFraction,period}))pos(v,k);
 for(const [k,v] of Object.entries({iceKgM2,liquidKgM2,vaporKgM2,dryGasMolM2}))nn(v,k);assert(poreFraction<=1);
 const k=gamma*Math.sqrt(alpha),cvol=gamma/Math.sqrt(alpha),D=capacityJm2K/cvol,delta=Math.sqrt(alpha*period/Math.PI),V=D*poreFraction;
 const mixedV=(dryGasMolM2+vaporKgM2/MW)*R*pos(TparcelK,'TparcelK')/(100*pos(pressureMbar,'pressureMbar'));
 return {conductivityWmK:k,volumetricCapacityJm3K:cvol,depthM:D,skinDepthM:delta,skinFraction:Math.min(1,delta/D),condensedIfUniformInSkinKgM2:Math.min(1,delta/D)*(iceKgM2+liquidKgM2),
 poreVolumeM3m2:V,freePoreVolumeUpperM3m2:V-iceKgM2/917-liquidKgM2/1000,notionalParcelM3m2:mixedV,parcelToTotalPoreVolume:mixedV/V};
}
// dry homogeneous slab under harmonic net imposed top flux and zero bottom flux.
// T_hat=F/(kq)·(e^(-qz)+e^(-q(2D-z)))/(1-e^(-2qD)), q=(1+i)/δ.
// Cell-averaging is exact, not midpoint sampling. Start from periodic field to avoid spin-up.
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],scale=(k,a)=>[k*a[0],k*a[1]];
const div=(a,b)=>{let v=b[0]**2+b[1]**2;return [(a[0]*b[0]+a[1]*b[1])/v,(a[1]*b[0]-a[0]*b[1])/v]};
export function harmonicSlab({gamma,alpha,D,period=SOL,fluxAmplitude=60,Tmean=220,phase=0}){
 for(const [k,v] of Object.entries({gamma,alpha,D,period,Tmean}))pos(v,k);nn(fluxAmplitude,'amplitude');assert(Number.isFinite(phase));
 const omega=2*Math.PI/period,delta=Math.sqrt(alpha*period/Math.PI),k=gamma*Math.sqrt(alpha),cvol=gamma/Math.sqrt(alpha),q=[1/delta,1/delta];
 const e=z=>{let x=z/delta;return scale(Math.exp(-x),[Math.cos(x),-Math.sin(x)])},factor=div([fluxAmplitude,0],scale(k,mul(q,sub([1,0],e(2*D))))), rotate=t=>[Math.cos(omega*t+phase),Math.sin(omega*t+phase)];
 function amplitude(a,b=a){assert(0<=a&&a<=b&&b<=D+1e-14);if(a===b)return mul(factor,add(e(a),e(2*D-a)));return mul(factor,div(add(sub(e(a),e(b)),sub(e(2*D-b),e(2*D-a))),scale(b-a,q)))}
 const at=(t,a,b=a)=>Tmean+mul(amplitude(a,b),rotate(t))[0],storage=t=>cvol*D*(at(t,0,D)-Tmean),surfaceFlux=t=>fluxAmplitude*Math.cos(omega*t+phase),integral=(a,b)=>fluxAmplitude/omega*(Math.sin(omega*b+phase)-Math.sin(omega*a+phase));
 const atFlux=(t,z)=>mul(mul(scale(k,q),mul(factor,sub(e(z),e(2*D-z)))),rotate(t))[0];
 return {delta,k,cvol,omega,meanK:Tmean,amplitude,at,storage,surfaceFlux,integral,atFlux};
}
export function inventory({layers,headVaporKg=0}){
 assert(Array.isArray(layers)&&layers.length);nn(headVaporKg,'finite head');
 let ice=0,liquid=0,vapor=headVaporKg,salt=0,H=LS*headVaporKg,C=0,depth=0;
 for(const l of layers){for(const key of ['iceKg','liquidKg','vaporKg','saltKg'])nn(l[key],key);pos(l.capacityJperK,'C');pos(l.dzM,'dz');assert(Number.isFinite(l.tempC)&&l.tempC> -273.15,'T(C)');
 C+=l.capacityJperK;ice+=l.iceKg;liquid+=l.liquidKg;vapor+=l.vaporKg;salt+=l.saltKg;depth+=l.dzM;H+=l.capacityJperK*l.tempC+LF*l.liquidKg+LS*l.vaporKg}
 return {ice,liquid,vapor,totalKg:ice+liquid+vapor,salt,C,depth,H};
}
export function balance(before,after,ledger,{energyAbsolute=1e-5,energyRelative=1e-10,massAbsolute=1e-8,saltAbsolute=1e-10}={}){
 const b=inventory(before),a=inventory(after),names=['absorbedSwJ','absorbedLwJ','emittedLwJ','sensibleIntoJ','bottomIntoJ'];assert.deepEqual(Object.keys(ledger).sort(),[...names].sort(),'unrecognized boundary or duplicate source');
 for(const k of names)assert(Number.isFinite(ledger[k]),k);for(const k of names.slice(0,3))nn(ledger[k],k);
 const net=ledger.absorbedSwJ+ledger.absorbedLwJ-ledger.emittedLwJ+ledger.sensibleIntoJ+ledger.bottomIntoJ,residualJ=a.H-b.H-net,gross=names.reduce((s,k)=>s+Math.abs(ledger[k]),0);
 assert(Math.abs(residualJ)<=energyAbsolute+energyRelative*gross,'enthalpy residual '+residualJ);assert(Math.abs(a.totalKg-b.totalKg)<=massAbsolute,'water conservation');assert(Math.abs(a.salt-b.salt)<=saltAbsolute,'salt conservation');assert(Math.abs(a.C-b.C)<=1e-9*Math.max(1,a.C),'C duplicated');assert(Math.abs(a.depth-b.depth)<1e-10,'geometry reset');
 return {residualJ,netBoundaryJ:net,absThroughputJ:gross,waterErrorKg:a.totalKg-b.totalKg,saltErrorKg:a.salt-b.salt};
}
export function holdoutCheck({trainIds,holdoutIds,targetInForcing,targetUsedToChooseTrials,scope,rows}){
 const ids=holdoutIds.map(String),reasons=[];if(!ids.length||!trainIds.length||ids.some(x=>trainIds.map(String).includes(x)))reasons.push('split not disjoint');
 if(targetInForcing!==false||targetUsedToChooseTrials!==false)reasons.push('target leakage not excluded');if(scope!=='dry-Jezero')reasons.push('unsupported physical transfer');
 for(const id of ids){const r=rows.find(x=>String(x.id)===id);if(!r||![r.rmseK,r.biasK,r.rangeErrorK,r.fractionHours].every(Number.isFinite)){reasons.push('missing measured holdout '+id);continue}
 if(r.fractionHours<.75||!r.hasNight||!r.hasAfternoon)reasons.push('incomplete coverage '+id);
 if(Math.abs(r.biasK)>3||Math.abs(r.rangeErrorK)>10)reasons.push('per-sol temperature error '+id);}
 if(rows.length!==ids.length||!rows.length||rows.some(r=>!ids.includes(String(r.id))))reasons.push('rows mismatched');
 const averageRmse=rows.length&&rows.every(r=>Number.isFinite(r.rmseK))?rows.reduce((s,r)=>s+r.rmseK,0)/rows.length:null;
 if(averageRmse===null||averageRmse>5)reasons.push('equal-sol mean RMSE outside gate');
 return {pass:!reasons.length,averageRmseK:averageRmse,reasons,scope:'local dry only'};
}
