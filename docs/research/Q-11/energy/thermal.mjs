// Q11 separable dry sensible-heat operator: normalized horizontal area, x=sin(latitude).
// This is an offline finite-volume EBM, not a phase-change or surface climate claim.
export const DAY=86400,YEAR=686.98,R=3389500,G=3.71,CP=730,E=.0934,S0=586.2,OB=25.19,SIGMA=5.670374419e-8,REFP=6.36,rad=Math.PI/180;
const finite=(x,min,max,k)=>{if(!Number.isFinite(x)||x<min||x>max)throw RangeError(k);return x};
export function dryReference(){return (.66/1.7)*(730/1004)*Math.pow((636/3.71)/(101325/9.81),.4)*Math.pow(R/6371000,-1.2)*Math.pow(1.02749,.8)*Math.pow((40/213*110.4)/(27/292*239),.6);}
export function dryDiffusion(p,{Dref=dryReference(),exponent=.4}={}){
 finite(p,0,5000,'total pressure mbar');finite(Dref,0,1,'D reference W m^-2 K^-1');finite(exponent,.4,1,'pressure sensitivity');
 return Dref*(p/REFP)**exponent;
}
export function makeGrid(n=36){if(!Number.isInteger(n)||n<6||n>180)throw RangeError('latitude intervals');
 return Array.from({length:n},(_,i)=>{const lo=-90+i*180/n,hi=lo+180/n,u=Math.sin(lo*rad),v=Math.sin(hi*rad);return {lo,hi,lat:(lo+hi)/2,u,v,w:(v-u)/2};});}
const center=b=>(b.u+b.v)/2;
export const mean=(b,a)=>b.reduce((z,v,i)=>z+v.w*a[i],0);
export function transport(b,T,p,Dspec={}){
 const D=dryDiffusion(p,Dspec),n=b.length;if(T.length!==n)throw Error('wrong temperature length');
 const f=Array(n+1).fill(0);
 for(let i=1;i<n;i++){if(Math.abs(b[i].u-b[i-1].v)>1e-10)throw Error('grid gap');f[i]=-D*(1-b[i].u**2)*(T[i]-T[i-1])/(center(b[i])-center(b[i-1]));}
 return {flux:f,source:b.map((v,i)=>(f[i]-f[i+1])/(v.v-v.u)),D};
}
export function orbit(day,{eccentric=true}={}){
 const M=((day/YEAR)%1+1)%1*2*Math.PI;
 let a=M;for(let i=0;i<8;i++)a-=(a-E*Math.sin(a)-M)/(1-E*Math.cos(a));
 const nu=2*Math.atan2(Math.sqrt(1+E)*Math.sin(a/2),Math.sqrt(1-E)*Math.cos(a/2));
 return {ls:eccentric?((nu/rad+251)%360+360)%360:(M/rad+251)%360,swNormal:eccentric?S0/(1-E*Math.cos(a))**2:S0};
}
// Day-average solar at latitude: analytic daily rotation average, area-average numerical quadrature in x.
function insolation(phi,d,S){const a=Math.sin(phi)*Math.sin(d),b=Math.cos(phi)*Math.cos(d);
 const H=Math.acos(Math.max(-1,Math.min(1,-a/Math.max(1e-14,b))));
 return Math.max(0,S*(H*a+b*Math.sin(H))/Math.PI);
}
export function dailySolar(b,ls,normal=S0/( (1-E*E)/(1+E*Math.cos((ls-251)*rad)) )**2,ob=OB){
 finite(normal,0,4000,'incident W/m² normal');const d=Math.asin(Math.sin(ob*rad)*Math.sin(ls*rad));
 // Integration at 48 subcells; no artificial renormalization to S/4 (closure tested).
 return b.map(({u,v})=>{let s=0;for(let j=0;j<48;j++)s+=insolation(Math.asin(u+(v-u)*(j+.5)/48),d,normal);return s/48;});
}
function tau(p){return .004*(100*p)**.4551;}
export function greenhouseFactor(p,{outside='flat'}={}){
 finite(p,0,5000,'pCO2');let q=Math.min(100,Math.max(6,p));
 const f=1+.75*tau(q);
 if(outside==='flat')return f;
 if(outside==='transparent-low')return 1+.75*tau(Math.min(p,100)); // clearly sensitivity, outside dry fit
 if(outside==='tail'){const base=S0*.75/4/SIGMA,T=(base*f)**.25;return (T+.017*(p-q))**4/base;}
 throw RangeError('outside');
}
export function olr(T,pCO2,options={}){finite(T,0,500,'Kelvin');return SIGMA*T**4/greenhouseFactor(pCO2,options);}
export function capacity(p,gamma=250){return finite(gamma,10,2000,'soil inertia')*Math.sqrt(YEAR*DAY/Math.PI)+CP*100*p/G;}
export function thermalStep(b,T,p,pc,orb,opts={}){
 const {Dspec={},albedo=.25,gamma=250,dt=DAY,geothermalWm2=0,outside='flat'}=opts;
 if(dt<=0)throw RangeError('time');const D=dryDiffusion(p,Dspec),C=capacity(p,gamma);
 const solar=(opts.insolation||dailySolar(b,orb.ls,orb.swNormal)).map((s,i)=>s*(1-finite(Array.isArray(albedo)?albedo[i]:albedo,0,.95,'albedo')));
 const n=b.length,rate=b.map((v,i)=>D*((i? (1-v.u*v.u)/(center(v)-center(b[i-1])):0)+(i<n-1?(1-v.v*v.v)/(center(b[i+1])-center(v)):0))/(v.v-v.u));
 const maxK=Math.max(...rate)+4*SIGMA*380**3,steps=Math.max(1,Math.ceil(dt*maxK/(.85*C)));
 const h=dt/steps,sw=mean(b,solar)*dt;let lw=0,J=0,adv=0,net=0,a=T.slice();
 for(let i=0;i<steps;i++){
 const F=transport(b,a,p,Dspec).source,IR=a.map(t=>olr(t,pc,{outside}));
 lw+=h*mean(b,IR);adv+=h*mean(b,F);J+=h*geothermalWm2;
 a=a.map((t,j)=>t+h*(solar[j]-IR[j]+F[j]+geothermalWm2)/C);
 }
 const stored=C*mean(b,a.map((t,i)=>t-T[i]));
 return {T:a,solar,olr:a.map(t=>olr(t,pc,{outside})),global:{absorbedJm2:sw,emittedJm2:lw,transportJm2:adv,sourceJm2:J,storedJm2:stored,residual:stored-sw+lw-J-adv},D,steps};
}
