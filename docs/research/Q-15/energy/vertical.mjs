// Q15 research only. Conservative flux-ordinate adding/doubling, homogeneous
// layers bottom->top. Direct beam μ exact; diffuse channels are integrated flux,
// not radiance. No LW, mass, phase production, or arbitrary energy correction.
const PI=Math.PI, MAX_TAU=8;
const scalar=(x,a,b,k)=>{if(!Number.isFinite(x)||x<a||x>b)throw RangeError(k);return x;};
const sum=a=>a.reduce((s,x)=>s+x,0),zero=n=>new Float64Array(n),matrix=n=>new Float64Array(n*n);
const eye=n=>{const out=matrix(n);for(let i=0;i<n;i++)out[i*n+i]=1;return out;};
const plus=(a,b)=>a.map((x,i)=>x+b[i]),minus=(a,b)=>a.map((x,i)=>x-b[i]),scale=(a,f)=>a.map(x=>f*x);
function mm(a,b,n){const c=matrix(n);for(let i=0;i<n;i++)for(let k=0;k<n;k++){const x=a[i*n+k];if(x!==0)for(let j=0;j<n;j++)c[i*n+j]+=x*b[k*n+j];}return c;}
function mv(a,b,n){const c=zero(n);for(let i=0;i<n;i++){let x=0;for(let j=0;j<n;j++)x+=a[i*n+j]*b[j];c[i]=x;}return c;}
function inverse(a,n){const b=a.slice(),c=eye(n);for(let k=0;k<n;k++){let j=k;for(let i=k+1;i<n;i++)if(Math.abs(b[i*n+k])>Math.abs(b[j*n+k]))j=i;
 if(Math.abs(b[j*n+k])<1e-14)throw Error('singular angular adding matrix');
 if(j!==k)for(let m=0;m<n;m++){[b[k*n+m],b[j*n+m]]=[b[j*n+m],b[k*n+m]];[c[k*n+m],c[j*n+m]]=[c[j*n+m],c[k*n+m]];}
 const q=b[k*n+k];for(let m=0;m<n;m++){b[k*n+m]/=q;c[k*n+m]/=q;}
 for(let i=0;i<n;i++)if(i!==k){const q=b[i*n+k];if(q!==0)for(let m=0;m<n;m++){b[i*n+m]-=q*b[k*n+m];c[i*n+m]-=q*c[k*n+m];}}
 }return c;}
const quadrature=new Map();
export function angularGrid(n=8){if(!Number.isInteger(n)||n<2||n>32)throw RangeError('half-stream count');if(quadrature.has(n))return quadrature.get(n);
 const rows=[];for(let k=1;k<=n;k++){let x=Math.cos(PI*(k-.25)/(n+.5)),dp;
 for(let h=0;h<30;h++){let p=1,q=x;for(let i=2;i<=n;i++){let r=((2*i-1)*x*q-(i-1)*p)/i;p=q;q=r;}dp=n*(x*q-p)/(x*x-1);let dx=q/dp;x-=dx;if(Math.abs(dx)<1e-15)break;}
 rows.push([(x+1)/2,1/((1-x*x)*dp*dp)]);}
 rows.sort((a,b)=>a[0]-b[0]);const mu=rows.map(x=>x[0]),w=rows.map(x=>x[1]),lambert=Float64Array.from(rows.map(([m,v])=>2*m*v));
 const grid={n,mu,w,lambert:scale(lambert,1/sum(lambert))};quadrature.set(n,grid);return grid;
}
// Azimuth-averaged HG phase (normalization over full solid angle: ∫p dΩ/4π=1).
// Normalizing the discrete probabilities closes scattering only; no observational fit.
function scatterProb(inMu,grid,g,nAz){const {n,mu,w}=grid,p=zero(2*n),si=Math.sqrt(Math.max(0,1-inMu*inMu)),g2=1+g*g;
 if(g===0){for(let j=0;j<2*n;j++)p[j]=w[j%n]/2;return scale(p,1/sum(p));}
 for(let j=0;j<2*n;j++){const m=(j<n?1:-1)*mu[j%n],a=inMu*m,b=si*Math.sqrt(Math.max(0,1-m*m));let v=0;
 for(let k=0;k<nAz;k++){const c=a+b*Math.cos(PI*(k+.5)/nAz);v+=(1-g*g)/(g2-2*g*c)**1.5;}
 p[j]=w[j%n]*v/(2*nAz);}
 return scale(p,1/sum(p));}
const phaseCache=new Map();
function phaseData(grid,g){const n=grid.n,k=n+':'+g;if(phaseCache.has(k))return phaseCache.get(k);
 const nAz=Math.abs(g)>.75?64:32,reflect=matrix(n),transmit=matrix(n);
 for(let j=0;j<n;j++){const p=scatterProb(-grid.mu[j],grid,g,nAz);for(let i=0;i<n;i++){reflect[i*n+j]=p[i];transmit[i*n+j]=p[n+i];}}
 const x={nAz,reflect,transmit,grid,g,beamTable:null};phaseCache.set(k,x);return x;}
// Optional linear interpolation only of normalized HG angular probabilities.
// Continuous extinction remains exact. Holdouts compare exact and cached paths.
const BEAM_N=256;
function beamProb(mu,P,mode){if(mode==='exact')return scatterProb(-mu,P.grid,P.g,P.nAz);
 if(mode!=='table')throw RangeError('beam phase mode');
 if(!P.beamTable)P.beamTable=Array.from({length:BEAM_N+1},(_,i)=>scatterProb(-i/BEAM_N,P.grid,P.g,P.nAz));
 const j=Math.min(BEAM_N-1,Math.floor(mu*BEAM_N)),f=mu*BEAM_N-j;
 return P.beamTable[j].map((x,i)=>x*(1-f)+P.beamTable[j+1][i]*f);
}
const layerCache=new Map();
function layerInput(l){return {tauVis:scalar(l.tauVis,0,MAX_TAU,'visible optical depth'),omega:scalar(l.omega??.93,0,1,'SSA'),g:scalar(l.g??.65,-.85,.85,'HG g')};}
function homogeneous(l,grid,seedRatio){const {n,mu}=grid,{tauVis:tau,omega,g}=l,key=[n,tau,omega,g,seedRatio].join(':');if(layerCache.has(key))return layerCache.get(key);
 const P=phaseData(grid,g);
 const k=tau===0||omega===0?0:Math.max(0,Math.ceil(Math.log2(tau/(seedRatio*mu[0])))),dt=tau/2**k;
 let R=matrix(n),T=matrix(n);for(let j=0;j<n;j++){const t=Math.exp(-dt/mu[j]),s=-Math.expm1(-dt/mu[j])*omega;
 for(let i=0;i<n;i++){R[i*n+j]=s*P.reflect[i*n+j];T[i*n+j]=s*P.transmit[i*n+j]+(i===j?t:0);}}
 // Thin layer: uncollided flux exact; the single-scattered photons leave this
 // *elementary* layer without rescattering. Doubling recovers all crossings.
 // Bound the sublayer/shortest ordinate ratio and test its refinement.
 const steps=[];for(let j=0;j<k;j++){const inv=inverse(minus(eye(n),mm(R,R,n)),n);
  // A_d = T inv; A_u = T R inv. R and inv commute (same R), no generic T commute.
  const A_d=mm(T,inv,n),A_u=mm(A_d,R,n);
  const nextR=plus(R,mm(A_u,T,n)),nextT=mm(A_d,T,n);
  steps.push({A_d,A_u,T});R=nextR;T=nextT;}
 const r={...l,R,T,steps,dt,P};layerCache.set(key,r);if(layerCache.size>192)layerCache.delete(layerCache.keys().next().value);return r;
}
function directSource(layer,mu,n,mode){let t=Math.exp(-layer.dt/mu),q=-Math.expm1(-layer.dt/mu)*layer.omega;
 if(q===0)return {up:zero(n),down:zero(n),trans:Math.exp(-layer.tauVis/mu)};
 const p=beamProb(mu,layer.P,mode);let up=scale(p.slice(0,n),q),down=scale(p.slice(n),q);
 for(const {A_d,A_u,T} of layer.steps){
  // Interface between identical cells: D = inv(I-R²)(down + R*t*up).
  // Outgoing diffuse top/bottom after adding both copies.
  const newUp=plus(up,plus(mv(A_u,down,n),scale(mv(A_d,up,n),t)));
  const newDown=plus(scale(down,t),plus(mv(A_d,down,n),scale(mv(A_u,up,n),t)));
  up=newUp;down=newDown;t*=t;
 }
 // Exact uncollided beam (also avoids accumulating rounding from many squarings).
 return {up,down,trans:Math.exp(-layer.tauVis/mu)};
}
function prepareStack(L,grid){const n=grid.n,B=[matrix(n)],ops=[];
 for(let i=0;i<L.length;i++){const l=L[i],b=B[i],F=inverse(minus(eye(n),mm(l.R,b,n)),n),M=mm(F,l.T,n),N=mm(F,l.R,n);
  // Down_i = M Down_i+1 + N Q_i + F srcDown_i.
  // Up_i+1 = Rlayer Down_i+1 + Tlayer (B_i Down_i + Q_i) + srcUp_i.
  const topB=plus(l.R,mm(mm(l.T,b,n),M,n));B.push(topB);ops.push({F,M,N,T:l.T});}
 return {B,ops};
}
function transport(stack,grid,sources,ground){const n=grid.n,m=sources.length,{B,ops}=stack,Q=[ground],offset=[];
 for(let i=0;i<m;i++){const {F,N,T}=ops[i],o=plus(mv(N,Q[i],n),mv(F,sources[i].down,n));offset.push(o);
  Q.push(plus(sources[i].up,mv(T,plus(Q[i],mv(B[i],o,n)),n)));}
 const D=Array(m+1),U=Array(m+1);D[m]=zero(n);
 for(let i=m-1;i>=0;i--)D[i]=plus(mv(ops[i].M,D[i+1],n),offset[i]);
 for(let i=0;i<=m;i++)U[i]=plus(mv(B[i],D[i],n),Q[i]);
 return {down:D.map(sum),up:U.map(sum)};
}
function ledger(flow,beam){const net=beam.map((x,i)=>x+flow.down[i]-flow.up[i]);
 return {reflected:flow.up.at(-1),diffuseAtGround:flow.down[0],layerAbsorbed:net.slice(1).map((x,i)=>x-net[i]),directAtGround:beam[0]};}
function packLedger(x){return Float64Array.from([x.directAtGround,x.diffuseAtGround,x.reflected,...x.layerAbsorbed]);}
// The prepared ray retains only compact flux response arrays. No column
// matrices, phase cache, geometry cache or closure holding them survives.
function rayInto(out,X,o,G,S,Ad,Af,weight=1){
 scalar(S,0,Number.MAX_VALUE,'horizontal SW');scalar(Ad,0,1,'direct hemispheric albedo');scalar(Af,0,1,'diffuse hemispheric albedo');
 const b=X[o],d=X[o+1],den=1-Af*G[1];if(den<=1e-12)throw Error('closed perfectly reflecting cavity');
 const a=(Ad*b+Af*d)/den,diff=d+a*G[1],R=S*(X[o+2]+a*G[2]),F=S*((1-Ad)*b+(1-Af)*diff);
 let A=0;for(let i=0;i<out.layerAbsorbed.length;i++){const v=S*(X[o+3+i]+a*G[3+i]);if(v< -1e-10*Math.max(1,S))throw Error('negative layer absorption');A+=v;out.layerAbsorbed[i]+=weight*v;}
 const residual=S-R-F-A;if(Math.abs(residual)>1e-9*Math.max(1,S))throw Error('vertical SW ledger fails');
 out.incoming+=weight*S;out.surfaceAbsorbed+=weight*F;out.reflected+=weight*R;out.directAtGround+=weight*S*b;out.diffuseAtGround+=weight*S*diff;out.residual+=weight*residual;
 return out;
}
const empty=n=>({incoming:0,surfaceAbsorbed:0,layerAbsorbed:Array(n).fill(0),reflected:0,directAtGround:0,diffuseAtGround:0,residual:0});
function rayEval(X,G,mu){return ({S=1,albedo,albedoDirect=albedo,albedoDiffuse=albedo})=>{
 const out=empty(G.length-3);if(mu===0){if(S!==0)throw RangeError('positive flux at horizon');return out;}
 return rayInto(out,X,0,G,S,albedoDirect,albedoDiffuse);
};}
export function prepareColumn({layers=[],nStreams=8,seedRatio=.004,beamMode='table'}={}){
 scalar(seedRatio,.0001,.05,'thin sublayer ratio');if(layers.length>8)throw RangeError('maximum eight pressure layers');const grid=angularGrid(nStreams),n=grid.n,input=layers.map(layerInput);if(sum(input.map(l=>l.tauVis))>MAX_TAU)throw RangeError('total optical depth');
 const L=input.map(l=>homogeneous(l,grid,seedRatio)),stack=prepareStack(L,grid),Z=L.map(()=>({up:zero(n),down:zero(n)})),G=packLedger(ledger(transport(stack,grid,Z,grid.lambert),L.map(()=>0).concat(0)));
 const rays=new Map();
 function coefficients(mu){scalar(mu,0,1,'solar zenith cosine');
  if(rays.has(mu))return rays.get(mu);if(mu===0)return zero(G.length);
  const B=Array(L.length+1),src=Array(L.length);B[L.length]=1;
  for(let i=L.length-1;i>=0;i--){const a=directSource(L[i],mu,n,beamMode);src[i]={up:scale(a.up,B[i+1]),down:scale(a.down,B[i+1])};B[i]=B[i+1]*a.trans;}
  const X=packLedger(ledger(transport(stack,grid,src,zero(n)),B));if(rays.size<16000)rays.set(mu,X);return X;
 }
 return {nStreams,seedRatio,beamMode,ground:G,coefficients,prepareRay:mu=>rayEval(coefficients(mu),G,mu),domain:{validatedMaxTau:3,validatedMinMu:.05,computedTotalTau:sum(input.map(l=>l.tauVis)),subdivisions:L.map(l=>l.steps.length)}};
}
export function prepareVerticalSW({mu,...opts}){return prepareColumn(opts).prepareRay(mu);}
export function verticalSW({S,mu,albedo,albedoDirect=albedo,albedoDiffuse=albedo,...opts}){return prepareVerticalSW({mu,...opts})({S,albedoDirect,albedoDiffuse});}
// geometry supplied directly by Q13 prepareGeometry, no independent orbit/forcing.
function dailyEval(packed,G,Snormal,normalizeTo){return albedo=>{
 const N=G.length-3,out=empty(N),stride=G.length+2;
 for(let o=0;o<packed.length;o+=stride){const mu=packed[o],weight=packed[o+1],A=typeof albedo==='function'?albedo(mu):{albedoDirect:albedo,albedoDiffuse:albedo};
  rayInto(out,packed,o+2,G,Snormal*mu,A.albedoDirect,A.albedoDiffuse,weight);}
 if(normalizeTo!==undefined){if(out.incoming===0&&normalizeTo>0)throw Error('sunlit forcing in geometric polar night');const f=out.incoming?normalizeTo/out.incoming:0;for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])out[k]*=f;out.layerAbsorbed=out.layerAbsorbed.map(x=>x*f);}
 out.residual=out.incoming-out.surfaceAbsorbed-out.reflected-sum(out.layerAbsorbed);return out;
};}
export function prepareDailyVerticalSW({prepared,Snormal,normalizeTo,...opts}){
 scalar(Snormal,0,Number.MAX_VALUE,'normal irradiance');if(normalizeTo!==undefined)scalar(normalizeTo,0,Number.MAX_VALUE,'existing daily irradiance');
 const col=prepareColumn(opts),active=Snormal>0&&normalizeTo!==0,r=active?prepared.filter(x=>x.mu>0&&x.weight>0):[],stride=col.ground.length+2,packed=zero(r.length*stride);
 for(let i=0;i<r.length;i++){packed[i*stride]=r[i].mu;packed[i*stride+1]=r[i].weight;packed.set(col.coefficients(r[i].mu),i*stride+2);}
 // Retain only 2+3+nLayers numbers per ray, one ground response per day.
 return dailyEval(packed,col.ground,Snormal,normalizeTo);
}
