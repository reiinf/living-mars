// Q13: directional direct solar beam + symmetric diffuse two-flux slabs.
// Bottom->top layers. No LW, mass, dust lifting or artificial event.
const PI=Math.PI,NN=(v,k)=>{if(!Number.isFinite(v)||v<0)throw RangeError(k);return v;};
const unit=(v,k)=>{if(NN(v,k)>1)throw RangeError(k);return v;};
const absg=(v)=>{if(!Number.isFinite(v)||Math.abs(v)>1)throw RangeError('g');return v;};
const clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const nodes=new Map();
function rule(n){
 if(!Number.isInteger(n)||n<2||n>64)throw RangeError('quadrature order');
 if(nodes.has(n))return nodes.get(n);
 const r=[];for(let i=0;i<Math.ceil(n/2);i++){let x=Math.cos(PI*(i+.75)/(n+.5)),p=0,q=0,d=0;
  for(let k=0;k<15;k++){p=1;q=0;for(let j=1;j<=n;j++){const v=((2*j-1)*x*p-(j-1)*q)/j;q=p;p=v;}d=n*(x*p-q)/(x*x-1);const y=x-p/d;if(Math.abs(y-x)<1e-15){x=y;break;}x=y;}
  const w=2/((1-x*x)*d*d);if(Math.abs(x)<1e-14)r.push([0,w]);else r.push([-x,w],[x,w]);
 }r.sort((a,b)=>a[0]-b[0]);nodes.set(n,r);return r;
}
// Same symmetric two-flux closure as Q12 for diffuse photons; direct photons
// instead use the true zenith cosine and extinction Beer-Lambert.
function diffuse({tauVis,omega,g,muD}){
 const x=(1-omega)*tauVis/muD,y=omega*(1-g)*tauVis/(2*muD),k=Math.sqrt(x*(x+2*y));
 if(k===0)return {r:y/(1+y),t:1/(1+y)};
 const sh=-.5*Math.expm1(-2*k),ch=.5*(1+Math.exp(-2*k)),den=k*ch+(x+y)*sh;
 return {r:y*sh/den,t:k*Math.exp(-k)/den};
}
// HG distribution: scatter angle c = cos(theta) and uniform azimuth.
// P(outgoing ray above local horizon) integrated analytically over azimuth,
// and numerically over scattering CDF. Neither scattering angle nor camera
// phase angle is surface solar incidence angle.
function cdf(c,g){
 return Math.abs(g)<1e-7?(1+c)/2:clamp((1-g*g)/(2*g)*(1/Math.sqrt(1+g*g-2*g*c)-1/(1+g)),0,1);
}
function inverse(q,g){return Math.abs(g)<1e-7?2*q-1:clamp((1+g*g-((1-g*g)/(1-g+2*g*q))**2)/(2*g),-1,1);}
export function upwardHG(mu,g=.65,n=16){
 unit(mu,'mu');absg(g);
 if(mu===0)return .5;if(g===1)return 0;if(g===-1)return 1;if(g===0)return .5;
 const w=Math.sqrt(Math.max(0,1-mu*mu));if(w<1e-12)return cdf(0,g);
 const a=cdf(-w,g),b=cdf(w,g);let p=a;
 for(const [x,weight] of rule(n)){
  const q=(a+b+x*(b-a))/2,c=inverse(q,g),azDen=w*Math.sqrt(Math.max(0,1-c*c));
  p+=(b-a)/2*weight*(azDen===0?(c<0?1:0):Math.acos(clamp(mu*c/azDen,-1,1))/PI);
 }
 return clamp(p,0,1);
}
function params(a,muD){
 const {tauVis,omega=.93,g=.65}=a;NN(tauVis,'visible extinction');unit(omega,'single scattering albedo');absg(g);if(tauVis>1000)throw RangeError('tau');
 return {...a,tauVis,omega,g,muD};
}
function response(p,mu,nSource){
 const {tauVis:T,omega,g,muD}=p,base=diffuse(p),part=-Math.expm1(-T/mu),trans=Math.exp(-T/mu);
 if(T===0||omega===0)return {...base,directTrans:trans,sourceUp:0,sourceDown:0};
 const up=upwardHG(mu,g),down=1-up;let sourceUp=0,sourceDown=0;
 // Integrate over direct-beam interaction probability rather than equal depth,
 // so thin/grazing/thick layers all receive correctly placed diffuse sources.
 for(const [x,weight] of rule(nSource)){
  const q=part*(1+x)/2,depth=Math.min(T,-mu*Math.log1p(-q));
  const top=diffuse({tauVis:depth,omega,g,muD}),bottom=diffuse({tauVis:T-depth,omega,g,muD}),den=1-top.r*bottom.r;
  const u=(up+bottom.r*down)/den,d=(down+top.r*up)/den,fac=.5*weight*part*omega;
  sourceUp+=fac*top.t*u;sourceDown+=fac*bottom.t*d;
 }
 return {...base,directTrans:trans,sourceUp,sourceDown};
}
const layerCache=new Map();
function makeLayers(layers,muD){
 const p=layers.map(a=>params(a,muD)),key=p.map(x=>[x.tauVis,x.omega,x.g,x.muD].join(',')).join('|');
 // A bounded response cache keys numerical inputs exactly; no rounding the
 // optical parameters or solar angles. Cache only common uniform profiles.
 if(!layerCache.has(key)){
  layerCache.set(key,{p,beam:new Map()});
  if(layerCache.size>48)layerCache.delete(layerCache.keys().next().value);
 }return layerCache.get(key);
}
function coefficients(stack,mu,nSource){
 const k=mu+':'+nSource;if(stack.beam.has(k))return stack.beam.get(k);
 const a=stack.p.map(p=>response(p,mu,nSource));
 if(stack.beam.size<12000)stack.beam.set(k,a);return a;
}
function instant(S,mu,coefs,{albedoDirect,albedoDiffuse}){
 const n=coefs.length,Ad=unit(albedoDirect,'directional hemispherical albedo'),Af=unit(albedoDiffuse,'diffuse hemispherical albedo');
 if(S===0)return {incoming:0,surfaceAbsorbed:0,layerAbsorbed:Array(n).fill(0),reflected:0,directAtGround:0,diffuseAtGround:0};
 const B=new Float64Array(n+1);B[n]=S;
 for(let i=n-1;i>=0;i--)B[i]=B[i+1]*coefs[i].directTrans;
 // Affine adding: U_i=R_i D_i+Q_i describes stack below interface i.
 const R=new Float64Array(n+1),Q=new Float64Array(n+1),D=new Float64Array(n+1),U=new Float64Array(n+1);
 R[0]=Af;Q[0]=Ad*B[0];
 for(let i=0;i<n;i++){const c=coefs[i],den=1-c.r*R[i];
  R[i+1]=c.r+c.t*c.t*R[i]/den;Q[i+1]=c.t*(R[i]*(c.r*Q[i]+c.sourceDown*B[i+1])/den+Q[i])+c.sourceUp*B[i+1];}
 for(let i=n-1;i>=0;i--){const c=coefs[i];D[i]=(c.t*D[i+1]+c.r*Q[i]+c.sourceDown*B[i+1])/(1-c.r*R[i]);}
 for(let i=0;i<=n;i++)U[i]=R[i]*D[i]+Q[i];
 const layerAbsorbed=coefs.map((c,i)=>Math.max(0,(B[i+1]-B[i])+D[i+1]+U[i]-D[i]-U[i+1]));
 const surfaceAbsorbed=(1-Ad)*B[0]+(1-Af)*D[0],reflected=U[n];
 if(Math.abs(surfaceAbsorbed+reflected+layerAbsorbed.reduce((a,b)=>a+b,0)-S)>1e-9*Math.max(1,S))throw Error('shortwave does not close');
 return {incoming:S,surfaceAbsorbed,layerAbsorbed,reflected,directAtGround:B[0],diffuseAtGround:D[0]};
}
export function directionalSW({S,mu,albedo,albedoDirect=albedo,albedoDiffuse=albedo,layers=[],muD=1/Math.sqrt(3),nSource=6}){
 NN(S,'incident SW');unit(mu,'mu');if(!(muD>0&&muD<=1))throw RangeError('diffuse closure cosine');
 if(S>0&&mu===0)throw RangeError('nonzero beam below geometric horizon');
 const stack=makeLayers(layers,muD);const c=S>0?coefficients(stack,mu,nSource):stack.p;
 return instant(S,mu,c,{albedoDirect,albedoDiffuse});
}
// Equal-area lat quadrature uses the exact Q11/Q12 five midpoint cells by
// default; solar hours integrated over actual daylight, by symmetry noon->sunset.
export function prepareGeometry({u,v},declinationRad,{nLat=5,nHour=8}={}){
 if(![u,v,declinationRad].every(Number.isFinite)||u< -1||v>1||v<=u||Math.abs(declinationRad)>PI/2||!Number.isInteger(nLat)||nLat<1||nLat>80)throw RangeError('solar geometry');
 const out=[];
 for(let j=0;j<nLat;j++){
  const z=u+(j+.5)/nLat*(v-u),a=z*Math.sin(declinationRad),b=Math.sqrt(Math.max(0,1-z*z))*Math.cos(declinationRad);
  const sunset=b===0?(a>0?PI:0):Math.acos(clamp(-a/b,-1,1));
  if(sunset===0)continue;
  for(const [x,w] of rule(nHour)){
   const h=sunset*(x+1)/2,mu=Math.max(0,a+b*Math.cos(h));if(mu>0)out.push({mu,weight:w*sunset/(2*PI*nLat)});
  }
 }return out;
}
const geometries=new Map();
function memoGeometry(band,decl,nLat,nHour){
 const k=[band.u,band.v,decl,nLat,nHour].join(',');if(geometries.has(k))return geometries.get(k);
 const v=prepareGeometry(band,decl,{nLat,nHour});
 if(geometries.size<30000)geometries.set(k,v);
 return v;
}
/** Solar daily mean: incident normal solar flux × instantaneous μ. Normalize
 * optional to audited Q12 incident scalar ONLY (not albedo or absorbed flux).
 * `albedo` may be a scalar Lambertian or a function of μ returning separate
 * hemispherical direct/diffuse albedos. No BRDF inferred from one-view radiance. */
export function dailySW({band,declinationRad,Snormal,albedo,layers=[],normalizeTo,muD=1/Math.sqrt(3),nLat=5,nHour=8,nSource=6,prepared}){
 NN(Snormal,'normal solar flux');if(normalizeTo!==undefined)NN(normalizeTo,'daily incident target');
 if(!(muD>0&&muD<=1))throw RangeError('diffuse closure cosine');
 const stack=makeLayers(layers,muD),q=prepared??memoGeometry(band,declinationRad,nLat,nHour),sum={incoming:0,surfaceAbsorbed:0,layerAbsorbed:layers.map(()=>0),reflected:0,directAtGround:0,diffuseAtGround:0};
 if(normalizeTo===0||Snormal===0)return sum;
 for(const {mu,weight} of q){
  const A=typeof albedo==='function'?albedo(mu):{albedoDirect:albedo,albedoDiffuse:albedo};
  const r=instant(Snormal*mu,mu,coefficients(stack,mu,nSource),A);
  for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])sum[k]+=weight*r[k];
  for(let i=0;i<layers.length;i++)sum.layerAbsorbed[i]+=weight*r.layerAbsorbed[i];
 }
 if(normalizeTo!==undefined){
  if(sum.incoming===0&&normalizeTo>0)throw Error('sunlit forcing in geometric polar night');
  const f=sum.incoming?normalizeTo/sum.incoming:0;for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])sum[k]*=f;
  sum.layerAbsorbed=sum.layerAbsorbed.map(v=>v*f);
 }
 return sum;
}


/** Prepare expensive angular optical response once for fixed day/band/layers.
 * Returns function of current albedo (including time-dependent frost fraction).
 * Coefficients packed as doubles: 5 per layer per ray, no quantization. Caller
 * owns lifetime; do not reuse this object if optical depth or layer properties change. */
export function prepareDailySW({band,declinationRad,Snormal,layers=[],normalizeTo,muD=1/Math.sqrt(3),nLat=5,nHour=8,nSource=6,prepared}){
 NN(Snormal,'normal solar flux');if(normalizeTo!==undefined)NN(normalizeTo,'daily incident target');if(!(muD>0&&muD<=1))throw RangeError('diffuse closure cosine');
 const q=prepared??memoGeometry(band,declinationRad,nLat,nHour),p=layers.map(a=>params(a,muD)),n=p.length,packed=new Float64Array(q.length*n*5);
 if(Snormal!==0&&normalizeTo!==0){let c=0;for(const {mu} of q)for(const l of p){const a=response(l,mu,nSource);for(const v of [a.r,a.t,a.directTrans,a.sourceUp,a.sourceDown])packed[c++]=v;}}
 return albedo=>{
  const sum={incoming:0,surfaceAbsorbed:0,layerAbsorbed:p.map(()=>0),reflected:0,directAtGround:0,diffuseAtGround:0};
  if(normalizeTo===0||Snormal===0)return sum;
  let at=0;for(const {mu,weight} of q){const coefs=[];for(let i=0;i<n;i++)coefs.push({r:packed[at++],t:packed[at++],directTrans:packed[at++],sourceUp:packed[at++],sourceDown:packed[at++]});
   const A=typeof albedo==='function'?albedo(mu):{albedoDirect:albedo,albedoDiffuse:albedo};const r=instant(Snormal*mu,mu,coefs,A);
   for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])sum[k]+=weight*r[k];for(let i=0;i<n;i++)sum.layerAbsorbed[i]+=weight*r.layerAbsorbed[i];}
  if(normalizeTo!==undefined){if(sum.incoming===0&&normalizeTo>0)throw Error('sunlit forcing in geometric polar night');const f=sum.incoming?normalizeTo/sum.incoming:0;for(const k of ['incoming','surfaceAbsorbed','reflected','directAtGround','diffuseAtGround'])sum[k]*=f;sum.layerAbsorbed=sum.layerAbsorbed.map(v=>v*f);}return sum;
 };
}
