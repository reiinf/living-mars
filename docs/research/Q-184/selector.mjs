/** Q184 derived optical selection kernel, not Mie or a complete weather solver. */
const W=111, BANDS=37, LIMIT=3840, COL_LIMIT=320;
function require(ok,msg){if(!ok)throw Error(msg)}
export const limits={rows:LIMIT,columns:COL_LIMIT,momentsPerRow:W,maxInputBytes:LIMIT*6*8,maxWorkingMomentsBytes:LIMIT*W*8};
const finite=Number.isFinite;
export function loadDerived(man,buffer){
 require(buffer instanceof ArrayBuffer&&buffer.byteLength===man.derived.bytes,'derived buffer size');
 const view={};for(const [k,v] of Object.entries(man.arrays)){require(v.offset%8===0&&v.offset>=0&&v.offset+8*v.count<=buffer.byteLength,'derived offsets');view[k]=new Float64Array(buffer,v.offset,v.count);require(view[k].every(finite),'derived finite')}
 const cells=man.cells.map(c=>({...c,log0:Math.log(c.bounds[2]),logSpan:Math.log(c.bounds[3])-Math.log(c.bounds[2])}));
 return {man,view,cells,tailCache:new Map()}
}
function validMoment(m,o=0){
 for(let k=0;k<W;k+=3){let e=m[o+k],s=m[o+k+1],g=m[o+k+2];if(!finite(e)||!finite(s)||!finite(g)||e<=0||s<0||s>e+1e-14||Math.abs(g)>s+1e-14)return false}
 return true
}
function locate(T,r,d){
 for(const c of d.cells){const b=c.bounds;if((r<=100?c.branch==='legacy':c.branch==='extended')&&T>=b[0]&&T<=b[1]&&r>=b[2]&&r<=b[3])return c}return null
}
function interpolate(T,r,c,d,out){
 const u=(T-c.bounds[0])/(c.bounds[1]-c.bounds[0]),v=(Math.log(r)-c.log0)/c.logSpan,v0=(1-u)*(1-v),v1=(1-u)*v,v2=u*(1-v),v3=u*v,M=d.view.moments,o=c.nodes.map(n=>n*W);
 for(let k=0;k<W;k++)out[k]=v0*M[o[0]+k]+v1*M[o[1]+k]+v2*M[o[2]+k]+v3*M[o[3]+k]
}
function powr(r){return [1,r**(-2/3),1/r,r**(-4/3),r**(-5/3),r**(-2)]}
function wave(x){const a=Math.max(x,.001);return 4*(1+6*a**(-2/3)+11/a)*(1+6*a**(-2/3)+13/a)*1.000001}
function tailCoeff(T,d){
 const t=d.tailCache.get(T);if(t)return t;
 const tail=d.view.tail,co=new Float64Array(6);let den=0;
 for(let i=0;i<tail.length;i+=8){const nu=tail[i],x=d.man.HC*nu/(10000*T),w=x<700?tail[i+1]*nu**3/Math.expm1(Math.min(x,700)):0;den+=w;for(let j=0;j<6;j++)co[j]+=w*tail[i+2+j]}
 require(den>0&&finite(den),'thermal bound weights');for(let j=0;j<6;j++)co[j]/=den;
 // Cache only exact T values in a bounded per-call map, not temperature rounding.
 if(d.tailCache.size<640)d.tailCache.set(T,co);return co
}
function maxBoundPlusMoment(T,r,m,d){
 const rp=powr(r),c=d.man.coeff,ray=d.man.ray;
 let hi=wave(2*Math.PI*r/5)+Math.max(Math.abs(m[0]),Math.abs(m[1]),Math.abs(m[2]));
 for(let j=0;j<35;j++){
  const band=d.man.bands[j],v=d.view[band.data];let b=0;
  if(band.kind==='all-wave'){for(let k=0;k<6;k++)b+=c[k]*rp[k]*v[k]}
  else {
   const q=d.view[band.cut];let l=0,h=q.length;
   while(l<h){const mid=(l+h)>>>1;if(r*q[mid]<.001)l=mid+1;else h=mid}
   const o=l*8;b=ray[0]*r*v[o]+ray[1]*r**4*v[o+1];for(let k=0;k<6;k++)b+=c[k]*rp[k]*v[o+k+2]
  }
  const i=(j+1)*3;hi=Math.max(hi,b+Math.max(Math.abs(m[i]),Math.abs(m[i+1]),Math.abs(m[i+2])))
 }
 const t=tailCoeff(T,d);let v=0;for(let k=0;k<6;k++)v+=c[k]*rp[k]*t[k];
 hi=Math.max(hi,v+Math.max(Math.abs(m[108]),Math.abs(m[109]),Math.abs(m[110])));
 require(finite(hi)&&hi>0,'finite quadrature bound');
 // Algebraically identical polynomial sums, tiny added conservatism for
 // reduction order/Math.pow differences, never a proof of IEEE interval.
 return hi*(1+2e-13)
}
function validateRows(rows,columns,method,mode){
 require(rows instanceof Float64Array&&rows.length%6===0&&rows.length>0&&rows.length/6<=LIMIT,'row count');
 require(Number.isInteger(columns)&&columns>0&&columns<=COL_LIMIT,'columns');
 require(['q172','q178'].includes(method)&&['finite','hybrid'].includes(mode),'explicit policy');
 let prev=-1,previousBin=-1;
 for(let i=0;i<rows.length;i+=6){
  const c=rows[i],T=rows[i+1],r=rows[i+2],a=rows[i+3],j=rows[i+4],k=rows[i+5];
  require(Number.isInteger(c)&&c>=0&&c<columns&&Number.isInteger(j)&&j>=0&&j<2&&Number.isInteger(k)&&k>=0&&k<6,'row topology');
  require(c===prev||c===prev+1,'order/missing column');if(c!==prev)previousBin=-1;
  require(j*6+k>previousBin,'duplicate or out-of-order bin');previousBin=j*6+k;prev=c;
  require(finite(T)&&T>=160&&T<=270&&finite(r)&&r>=.8&&r<=250&&finite(a)&&a>0,'positive finite optical domain')
 }
 require(prev===columns-1,'missing columns')
}
function classify(T,r,area,remain,method,mode,d,m){
 const {man}=d,cell=locate(T,r,d);
 if(method==='q178'&&r>150)return ['large-exact',0];
 if(method==='q172'&&!cell)return ['outside',0];
 if(cell){interpolate(T,r,cell,d,m);require(validMoment(m),'passive table moments')}
 else{m.fill(0);for(let k=0;k<W;k+=3)m[k]=1}
 if(method==='q172'){
  if(!validMoment(m)||m.some(x=>x>man.UPPER))return ['passive',0];
  const c=area*man.DIFF;if(c<=remain)return ['finite-bound',c];
  const e=area*cell.envelope;if(mode==='hybrid'&&cell.empiricalAccepted&&e<=remain)return ['empirical',e];
  return ['budget-or-unvalidated',0]
 }
 let mx=0;for(let k=0;k<W;k++)mx=Math.max(mx,Math.abs(m[k]));
 const coarse=area*(man.UPPER+mx);if(coarse<=remain)return [cell?'global-table':'global-representative',coarse];
 if(r<=100){const c=area*maxBoundPlusMoment(T,r,m,d);if(c<=remain)return [cell?'quadrature-table':'quadrature-representative',c]}
 if(cell&&mode==='hybrid'&&cell.empiricalAccepted){const c=area*cell.envelope;if(c<=remain)return ['empirical',c]}
 return ['exact',0]
}
function aggregate(rows,mom,dec,columns){
 const agg=new Float64Array(columns*2*W),unresolved=new Float64Array(columns);let missing=0;
 for(let i=0,j=0;i<rows.length;i+=6,j++){
  const c=rows[i],a=rows[i+3],l=rows[i+4],o=(2*c+l)*W,p=j*W;
  if(dec[2*j+1]===0){unresolved[c]++;missing++;continue}
  for(let k=0;k<W;k++)agg[o+k]+=a*mom[p+k]
 }
 return {agg,unresolved,missing}
}
export function select(rows,columns,method,mode,d){
 validateRows(rows,columns,method,mode);d.tailCache.clear();
 const n=rows.length/6,decision=new Float64Array(n*2),mom=new Float64Array(n*W),budget=new Float64Array(columns).fill(d.man.BUDGET),fallback=new Int32Array(n),m=new Float64Array(W),codes=d.man.codes;let nf=0;
 for(let i=0,j=0;i<rows.length;i+=6,j++){
  const c=rows[i],T=rows[i+1],r=rows[i+2],a=rows[i+3];const [kind,cost]=classify(T,r,a,budget[c],method,mode,d,m);
  const k=codes.indexOf(kind);require(k>=0&&finite(cost)&&cost>=0&&cost<=budget[c],'bounded decision');decision[2*j]=k;decision[2*j+1]=cost;
  if(cost===0){fallback[nf++]=j;continue}
  budget[c]-=cost;mom.set(m,j*W)
 }
 const partial=aggregate(rows,mom,decision,columns);
 require(partial.missing===nf,'fallback count');d.tailCache.clear();
 return {rows,columns,decision,mom,budget,fallback:fallback.slice(0,nf),...partial,complete:nf===0}
}
export function finish(state,list,values){
 require(!state.complete,'no unresolved fallback');
 require(list instanceof Int32Array&&list.length===state.fallback.length&&values instanceof Float64Array&&values.length===list.length*W,'all exact fallback rows required');
 for(let i=0;i<list.length;i++)require(list[i]===state.fallback[i]&&validMoment(values,i*W),'exact fallback identity/passivity');
 const agg=new Float64Array(state.columns*2*W);let p=0;
 // Re-add in original row order, not partial plus fallback (roundoff).
 for(let j=0;j<state.rows.length/6;j++){
  const i=j*6,c=state.rows[i],area=state.rows[i+3],l=state.rows[i+4],o=(2*c+l)*W;
  let m=state.mom,base=j*W;if(p<list.length&&list[p]===j){m=values;base=p*W;p++}
  for(let k=0;k<W;k++)agg[o+k]+=area*m[base+k]
 }
 require(p===list.length,'all exact fallback rows resolved');return {agg,complete:true,missing:0}
}
export function resultVector(s){const out=new Float64Array(s.decision.length+s.budget.length+s.unresolved.length+s.agg.length);let i=0;for(const x of [s.decision,s.budget,s.unresolved,s.agg]){out.set(x,i);i+=x.length}return out}
