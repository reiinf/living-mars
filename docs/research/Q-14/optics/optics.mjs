// Q14 independent plane-parallel monochromatic photon-transport benchmark.
// Optical depth vertical, incoming beam normalized to ONE horizontal energy unit.
// Actual escaped/absorbed fractions plus directional peel-off pi*I/Fnormal (not hemispheric).
const RAD=Math.PI/180,PI=Math.PI,clamp=x=>Math.max(-1,Math.min(1,x)),sum=a=>a.reduce((z,x)=>z+x,0);
function valid(x,a,b,k){if(!Number.isFinite(x)||x<a||x>b)throw RangeError(k);return x;}
function rng(seed){let a=seed>>>0;return ()=>{a=(a+0x6d2b79f5)|0;let t=Math.imul(a^(a>>>15),a|1);t^=t+Math.imul(t^(t>>>7),t|61);return ((t^(t>>>14))>>>0)+.5;};}
function rand(seed){const p=rng(seed);return ()=>p()/4294967296;}
export function hgPhase(g=.65){valid(g,-.95,.95,'HG g');return {name:'HG '+g,p:c=>(1-g*g)/(1+g*g-2*g*clamp(c))**1.5,sample:u=>Math.abs(g)<1e-10?2*u-1:clamp((1+g*g-((1-g*g)/(1-g+2*g*u))**2)/(2*g)),g};}
function interp(a,x){let k=0;while(k<a.length-2&&x>a[k+1][0])k++;let [x0,y0]=a[k],[x1,y1]=a[k+1];let f=(x-x0)/(x1-x0);return y0+f*(y1-y0);}
// Relative 4π-normalized side scattering from Clancy 2003 Fig10 lower red.
// 0–20 smooth extension and 130–180 forward lobe explicitly NOT measured by these EPFs.
// Match exactly the side curve; normalize missing forward area only, without observed radiance.
export function sidePhase({width=24,upper=false,ice=false}={}){
 valid(width,5,50,'forward lobe width deg');
 const dustLower=[[0,.205],[20,.205],[30,.205],[40,.205],[50,.205],[60,.207],[70,.235],[80,.25],[90,.30],[100,.385],[110,.49],[120,.625],[130,.82]];
 const dustUpper=[[0,.26],[20,.26],[30,.245],[40,.235],[50,.255],[60,.278],[70,.281],[80,.295],[90,.327],[100,.395],[110,.49],[120,.625],[130,.83]];
 const iceType1=[[0,.78],[20,.64],[30,.51],[40,.38],[50,.23],[60,.20],[70,.24],[80,.26],[90,.29],[100,.30],[110,.32],[120,.47],[130,.72]];
 const points=ice?iceType1:upper?dustUpper:dustLower,cut=points.at(-1)[1];
 const shape=alpha=>alpha<130?0:Math.exp(-(((180-alpha)/width)**2))-Math.exp(-((50/width)**2));
 const base=alpha=>alpha<130?interp(points,alpha):cut;
 // Uniform grid in cos scattering angle, weight dcos/2. Table and inverse-CDF use same approximation.
 const N=4096,ang=c=>Math.acos(clamp(-c))/RAD,dx=2/N,C=Array.from({length:N},(_,i)=>-1+(i+.5)*dx);
 const b=sum(C.map(c=>base(ang(c))))/N,area=sum(C.map(c=>shape(ang(c))))/N;
 const amp=(1-b)/area;if(!(amp>0))throw Error('phase normalization');
 const V=C.map(c=>base(ang(c))+amp*shape(ang(c))),cdf=new Float64Array(N+1);for(let i=0;i<N;i++)cdf[i+1]=cdf[i]+V[i]/N;cdf[N]=1;
 return {name:'TES side '+(ice?'ice ':upper?'upper ':'lower ')+width,p:c=>V[Math.max(0,Math.min(N-1,Math.floor((clamp(c)+1)*N/2)))],sample:u=>{let l=0,r=N;while(r-l>1){let m=(l+r)>>1;if(cdf[m]<=u)l=m;else r=m;}return -1+dx*(l+(u-cdf[l])/(cdf[l+1]-cdf[l]));},g:sum(C.map((c,i)=>c*V[i]))/N,amp,width,normalized:sum(V)/N,points};
}
const surface=shape=>{const [q=0,az=0]=shape??[];if(Math.abs(q)*4/9+Math.abs(az)>1)throw Error('nonpositive BRDF');return {q,az,bound:1+Math.abs(q)*4/9+Math.abs(az),ratio:(inc,out)=>1+q*(inc[2]-2/3)*(out[2]-2/3)+az*(inc[0]*out[0]+inc[1]*out[1])};};
function reflected(R,u,s){ // incoming propagation u points down; reverse to incoming outward direction.
 const inc=[-u[0],-u[1],-u[2]];
 while(true){const mu=Math.sqrt(R()),phi=2*PI*R(),x=Math.sqrt(1-mu*mu),out=[x*Math.cos(phi),x*Math.sin(phi),mu];if(R()*s.bound<=s.ratio(inc,out))return out;}
}
function scatter(R,u,p){
 const mu=p.sample(R()),a=2*PI*R(),s=Math.sqrt(Math.max(0,1-mu*mu)),xy=Math.hypot(u[0],u[1]);let v,w;
 if(xy<1e-10){v=[1,0,0];w=[0,u[2]>=0?1:-1,0];}
 else {v=[-u[1]/xy,u[0]/xy,0];w=[-u[2]*u[0]/xy,-u[2]*u[1]/xy,xy];}
 const c=Math.cos(a)*s,d=Math.sin(a)*s;return [mu*u[0]+c*v[0]+d*w[0],mu*u[1]+c*v[1]+d*w[1],clamp(mu*u[2]+c*v[2]+d*w[2])];
}
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
export function geometry({incidence,emission,relativeAzimuth}){valid(incidence,0,89.9,'incidence');valid(emission,-89.95,89.95,'emission');valid(relativeAzimuth,0,180,'azimuth');
 const i=incidence*RAD,e=emission*RAD,ph=relativeAzimuth*RAD,mu0=Math.cos(i),mu=Math.cos(e),view=[Math.sin(e)*Math.cos(ph),Math.sin(e)*Math.sin(ph),mu],sun=[Math.sin(i),0,mu0];
 return {mu0,mu,view,sun,phase:Math.acos(clamp(dot(view,sun)))/RAD};}
const MAX=112,idx=(n,m)=>n*MAX+m;
export function trace({tau,incidence,views,phase=hgPhase(.65),shape=[0,0],photons=20000,seed=1}){
 valid(tau,0,5,'tau');if(!Number.isInteger(photons)||photons<1)throw Error('photons');
 const G=views.map(v=>geometry({incidence,...v})),mu0=Math.cos(incidence*RAD),sun=[Math.sin(incidence*RAD),0,mu0],R=rand(seed),s=surface(shape),size=MAX*MAX;
 const esc=new Float64Array(size),atm=new Float64Array(size),ground=new Float64Array(size),tail=new Float64Array(size),peel=G.map(()=>new Float64Array(size));
 const groundPaths=G.map(v=>Math.exp(-tau/v.mu)),events=new Set();
 for(let j=0;j<photons;j++){
 let z=0,u=[-sun[0],0,-mu0],n=0,m=0;
 for(let step=0;step<MAX-1;step++){
  let h=idx(n,m);events.add(h);const len=-Math.log(R()),next=z-u[2]*len;
  if(next<0){esc[h]++;break;}
  if(next>=tau){
    ground[h]++;m++;h=idx(n,m);events.add(h);
    const inc=[-u[0],-u[1],-u[2]];
    for(let k=0;k<G.length;k++)peel[k][h]+=mu0*s.ratio(inc,G[k].view)*groundPaths[k];
    z=tau;u=reflected(R,u,s);
  }else{
    z=next;atm[h]++;n++;h=idx(n,m);events.add(h);
    for(let k=0;k<G.length;k++){const v=G[k];peel[k][h]+=mu0*phase.p(dot(u,v.view))*Math.exp(-z/v.mu)/(4*v.mu);}
    u=scatter(R,u,phase);
  }
  if(step===MAX-2)tail[h]++;
 }
 }
 const cells=[...events].map(h=>({n:Math.floor(h/MAX),m:h%MAX,e:esc[h]/photons,a:atm[h]/photons,s:ground[h]/photons,t:tail[h]/photons,p:peel.map(v=>v[h]/photons)}));
 return {tau,incidence,mu0,photons,seed,phase:phase.name,shape,views:G.map(v=>({mu:v.mu,phase:v.phase})),cells};
}
export function evaluate(cache,A,omega){
 valid(A,0,1,'surface hemispheric A');valid(omega,0,1,'SSA');const I=cache.views.map(()=>0);let R=0,S=0,H=0,tail=0;
 // Analog conservative trajectories weighted by ω^numberScatter * A^numberSurface,
 // so each candidate shares identical photon histories. No observational normalization.
 for(const c of cache.cells){const w=omega**c.n*A**c.m;R+=w*c.e;S+=w*(1-A)*c.s;H+=w*(1-omega)*c.a;tail+=w*c.t;for(let i=0;i<I.length;i++)I[i]+=w*c.p[i];}
 return {A,omega,reflect:R,surfaceAbsorbed:S,airAbsorbed:H,truncated:tail,residual:1-R-S-H-tail,if:I,lambertEquivalent:I.map(v=>v/cache.mu0)};
}
export function forward(input){return evaluate(trace(input),input.A,input.omega);}
