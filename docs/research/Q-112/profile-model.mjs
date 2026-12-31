/** Typed-array, closed-grid Q58 fixed paired solver. No source/sink, no IX. */
const G=3.71,RHO=1000,NU=1.5e-6,NROUGH=.0545;
const bits=new Float64Array(1),words=new Uint32Array(bits.buffer);
bits[0]=1;
if(words[1]!==0x3ff00000)throw Error('little-endian binary64 required');
const spacings=Float64Array.from({length:2047},(_,i)=>i===0?Number.MIN_VALUE:2**(i-1075));
function spacing(x){bits[0]=x;return spacings[(words[1]>>>20)&2047];}
function requireThat(x,msg){if(!x)throw Error(msg);}
function f64(a,n,name,positive=false){requireThat(a instanceof Float64Array&&a.buffer instanceof ArrayBuffer&&a.length===n,'shape '+name);for(const x of a)requireThat(Number.isFinite(x)&&Math.abs(x)<=1e12&&(!positive||x>=1e-9),'finite/bounded '+name);return a.slice();}
function u8(a,n,name){requireThat(a instanceof Uint8Array&&a.buffer instanceof ArrayBuffer&&a.length===n,'shape '+name);for(const x of a)requireThat(x===0||x===1,'boolean '+name);return a.slice();}
function dimensions(rows,cols){requireThat(Number.isSafeInteger(rows)&&Number.isSafeInteger(cols)&&rows>0&&cols>0&&rows*cols<=1e6,'grid dimensions');return rows*cols;}
export function unpack(buffer){
 requireThat(buffer instanceof ArrayBuffer&&buffer.byteLength>=24,'fixture header');
 const dv=new DataView(buffer);requireThat(String.fromCharCode(...new Uint8Array(buffer,0,8))==='LMQ64V1\0','fixture magic');
 const rows=dv.getUint32(8,true),cols=dv.getUint32(12,true),N=dimensions(rows,cols),dy=dv.getFloat64(16,true);
 requireThat(buffer.byteLength===24+8*(4*N+rows)+N,'fixture byte length');
 let o=24;const take=n=>{const a=new Float64Array(buffer,o,n);o+=8*n;return a;};
 return {rows,cols,dy,z:take(N),area:take(N),dx:take(rows),initial:take(N),reference:take(N),mask:new Uint8Array(buffer,o,N)};
}
function sum(v){let s=0,c=0;for(let i=0;i<v.length;i++){const y=v[i]-c,t=s+y;c=(t-s)-y;s=t;}return s;}
function energy(z,A,v){let s=0,c=0;for(let i=0;i<v.length;i++){const y=(z[i]*v[i]+.5*v[i]*v[i]/A[i])-c,t=s+y;c=(t-s)-y;s=t;}return s;}
function q(h,D,d,w,nu,n,g){
 if(!(h>0&&D>0))return 0;
 const aa=3*nu,bb=g*h*h*(D/d),cc=g*n*n*Math.pow(h,2/3);
 return w*h*(2*bb/(aa+Math.sqrt(aa*aa+4*cc*bb)));
}
// Q112: retain exact Q64 arithmetic/order; reuse coefficient only if
// consecutive positive binary64 h values are equal inside one face.
export const profile={positiveFaces:0,positiveFluxCalls:0,powCalls:0};
function sweep(v,z,A,c,dt,nu,n,g,acc){
 const {a,b,d,w}=c;let diss=0,moved=0,transfers=0;
 const aa=3*nu,aa2=aa*aa,gNN=g*n*n;
 for(let i=0;i<a.length;i++){
   let s=a[i],t=b[i],hs=v[s]/A[s],ht=v[t]/A[t];let D=(z[s]-z[t])+(hs-ht);
   if(D<0){const s0=s;s=t;t=s0;const h0=hs;hs=ht;ht=h0;D=-D;}
   const h=hs-Math.max(0,z[t]-z[s]);
   if(!(D>0&&h>0&&v[s]>0))continue;
   const As=A[s],At=A[t],inv=1/As+1/At,eq=D/inv,di=d[i],wi=w[i];
   profile.positiveFaces++;profile.positiveFluxCalls++;profile.powCalls++;
   let previousH=h,cc=gNN*Math.pow(h,2/3);
   let bb=g*h*h*(D/di);
   const initialFlux=wi*h*(2*bb/(aa+Math.sqrt(aa2+4*cc*bb)));
   let hi=Math.min(v[s],eq,h*As,dt*initialFlux),lo=0;
   for(let k=0;k<37;k++){
     const x=(lo+hi)/2,hh=Math.max(0,h-x/As),dd=Math.max(0,D-x*inv);
     let flux=0;
     if(hh>0&&dd>0){profile.positiveFluxCalls++;
       if(hh!==previousH){profile.powCalls++;previousH=hh;cc=gNN*Math.pow(hh,2/3);}
       bb=g*hh*hh*(dd/di);
       flux=wi*hh*(2*bb/(aa+Math.sqrt(aa2+4*cc*bb)));
     }
     if(x<dt*flux)lo=x;else hi=x;
   }
   let x=(lo+hi)/2;const old=v[s],dest=v[t],quant=Math.max(spacing(old),spacing(dest+x));
   x=Math.floor(x/quant)*quant;const debit=old-(old-x);
   if(!(debit>=0&&debit<=eq&&debit<=h*As&&debit<=old))continue;
   v[s]=old-debit;v[t]=dest+debit;diss+=D*debit-0.5*debit*debit*inv;moved+=debit;transfers+=(debit>0);
 }
 acc[0]+=diss;acc[1]+=moved;acc[2]+=transfers;
}
export class Solver{
 #z;#A;#v;#mask;#colors;#nu;#n;#g;#mobile;#bytes;#prune;#valid;
 constructor(input,{nu=NU,n=NROUGH,g=G,mobile=true}={}){
   const {rows,cols,dy}=input,N=dimensions(rows,cols);
   requireThat(Number.isFinite(dy)&&dy>=1e-9&&dy<=1e12,'dy');
   requireThat([nu,n,g].every(x=>Number.isFinite(x)&&x>=1e-9&&x<=1e6)&&typeof mobile==='boolean','friction/mobile');
   this.#nu=nu;this.#n=n;this.#g=g;this.#mobile=mobile;
   const z=this.#z=f64(input.z,N,'bed'),A=this.#A=f64(input.area,N,'area',true),v=this.#v=f64(input.initial,N,'volume'),dx=f64(input.dx,rows,'dx',true);
   const valid=this.#valid=input.valid===undefined?new Uint8Array(N).fill(1):u8(input.valid,N,'valid');
   this.#mask=input.mask===undefined?new Uint8Array(N).fill(1):u8(input.mask,N,'mask');
   let z0=Infinity;
   for(let i=0;i<N;i++){requireThat(v[i]>=0&&(valid[i]||v[i]===0),'stock/invalid cell');if(valid[i])z0=Math.min(z0,z[i]);}
   requireThat(Number.isFinite(z0),'no valid cells');
   let H=-Infinity;for(let i=0;i<N;i++){z[i]=valid[i]?z[i]-z0:0;if(v[i]>0)H=Math.max(H,z[i]+v[i]/A[i]);}
   // same Q52 exact closed-head pruning and ordered color lists
   const colors=[];let total=0,remaining=0;
   for(let k=0;k<4;k++){
     const a=[],b=[],d=[],w=[];
     const add=(i,j,dd,ww)=>{if(!valid[i]||!valid[j])return;total++;if(Math.max(z[i],z[j])<=H+1e-8){a.push(i);b.push(j);d.push(dd);w.push(ww);remaining++;}};
     if(k<2){for(let r=0;r<rows;r++)for(let c=k;c<cols-1;c+=2){const i=r*cols+c;add(i,i+1,dx[r],dy);}}
     else{for(let r=k-2;r<rows-1;r+=2)for(let c=0;c<cols;c++){const i=r*cols+c;add(i,i+cols,dy,(dx[r]+dx[r+1])/2);}}
     colors.push({a:Int32Array.from(a),b:Int32Array.from(b),d:Float64Array.from(d),w:Float64Array.from(w)});
   }
   this.#colors=colors;this.#prune={initial_max_wet_head_m:Number.isFinite(H)?H:null,total_faces:total,remaining_faces:remaining};
   this.#bytes=z.byteLength+A.byteLength+v.byteLength+valid.byteLength+this.#mask.byteLength+colors.reduce((s,c)=>s+c.a.byteLength+c.b.byteLength+c.d.byteLength+c.w.byteLength,0);
 }
 run({duration=3600,dt=.46875,record=6,onProgress=()=>{}}={}){
   requireThat(Number.isFinite(duration)&&duration>=0&&duration<=1e8&&Number.isFinite(dt)&&dt>0&&duration/dt<=1e6&&Number.isSafeInteger(record)&&record>=1&&record<=1000&&typeof onProgress==='function','time/steps');
   const z=this.#z,A=this.#A,v=this.#v.slice(),mask=this.#mask,colors=this.#colors;
   const start=sum(v),E0=energy(z,A,v),acc=new Float64Array(3),rows=[];let t=0,steps=0;
   const row=()=>{let outside=0,wet=0;for(let i=0;i<v.length;i++){if(!mask[i])outside+=v[i];if(v[i]>0)wet++;requireThat(Number.isFinite(v[i])&&v[i]>=0,'state ledger');}const r={time_s:t,volume_residual_m3:sum(v)-start,PE_residual_J:this.#g*RHO*(energy(z,A,v)+acc[0]-E0),outside_m3:outside,gross_m3:acc[1],wet_cells:wet};rows.push(r);onProgress({...r});};
   const clock=performance.now();row();
   for(let j=1;j<=record;j++){
     const target=duration*j/record;
     while(t<target-1e-12){
       const h=Math.min(dt,target-t);
       if(this.#mobile){for(let k=0;k<4;k++){const c=colors[steps%2===0?k:3-k];sweep(v,z,A,c,h,this.#nu,this.#n,this.#g,acc);}}
       const next=t+h;requireThat(next>t&&steps<1e6,'step stagnation/cap');t=next;steps++;
     }
     row();
   }
   return {final:v,rows,seconds:(performance.now()-clock)/1000,steps,transfers:acc[2],pruning:{...this.#prune},core_typed_array_bytes:this.#bytes+v.byteLength+acc.byteLength};
 }
}
export function compare(run,reference,initial,mask){
 requireThat(run&&run.final instanceof Float64Array&&reference instanceof Float64Array&&reference.length===run.final.length&&initial instanceof Float64Array&&initial.length===reference.length&&mask instanceof Uint8Array&&mask.length===reference.length&&Array.isArray(run.rows)&&run.rows.length>0,'comparison shape');
 let l1=0,linf=0,count=0,change=0,external=0;
 for(let i=0;i<reference.length;i++){
   requireThat(Number.isFinite(reference[i])&&reference[i]>=0&&Number.isFinite(initial[i])&&initial[i]>=0&&Number.isFinite(run.final[i])&&run.final[i]>=0&&(mask[i]===0||mask[i]===1),'comparison state');
   const d=Math.abs(run.final[i]-reference[i]);l1+=d;linf=Math.max(linf,d);count+=Object.is(run.final[i],reference[i])?0:1;change+=Math.abs(reference[i]-initial[i]);if(!mask[i])external+=reference[i];
 }
 requireThat([l1,linf,change,external].every(Number.isFinite),'comparison aggregate overflow');const outside=run.rows.at(-1).outside_m3;requireThat(run.rows.every(x=>Number.isFinite(x.outside_m3)&&x.outside_m3>=0&&Number.isFinite(x.volume_residual_m3)&&Number.isFinite(x.PE_residual_J)),'comparison ledger');
 return {field_L1_m3:l1,field_Linf_m3:linf,unequal_cells:count,field_L1_over_reference_change:change?l1/change:null,reference_outside_m3:external,external_relative_error:external?(outside-external)/external:null,max_volume_residual_m3:Math.max(...run.rows.map(x=>Math.abs(x.volume_residual_m3))),max_PE_residual_J:Math.max(...run.rows.map(x=>Math.abs(x.PE_residual_J)))};
}
