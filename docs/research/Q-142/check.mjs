export function check(value,ref,scale=1){
 if(value.length!==ref.length)throw Error('output shape '+value.length+' '+ref.length);
 let maxAbs=0,maxScaled=0,exact=0,worst=-1;
 for(let i=0;i<ref.length;i++){const e=Math.abs(value[i]-ref[i]),tol=scale*2e-10+2e-12*Math.abs(ref[i]);if(Object.is(value[i],ref[i]))exact++;if(e>maxAbs){maxAbs=e;worst=i}maxScaled=Math.max(maxScaled,e/tol);if(!Number.isFinite(value[i])||e>tol)throw Error('parity '+i+' '+value[i]+' '+ref[i]+' e='+e+' tol='+tol)}
 return {count:ref.length,exact,maxAbs,maxScaled,worst}
}
export function guards(x,kind,flags){
 const guards=[];function add(label,mut){const b=x.slice();mut(b);guards.push({label,kind,flags,snapshot:b.buffer})}
 add('nonfinite',b=>b[0]=NaN);add('liquid',b=>{b[3]=.1;b[1]=Math.max(.2,b[1])});add('trace',b=>b[1]=b[0]*.05);add('temp',b=>b[8]=100);add('surfaceTemp',b=>b[10]=501);add('pressure',b=>{b[0]*=1e-6;b[1]=b[2]=b[3]=0;b[4]*=1e-6;b[5]=b[6]=b[7]=0});add('solarAngle',b=>{b[12]=1;b[13]=0});add('negativeStock',b=>b[2]=-.1);add('slant',b=>{b[12]=1;b[13]=1e-16;b[1]=Math.max(.1,b[1]);b[2]=b[3]=0});return guards
}
