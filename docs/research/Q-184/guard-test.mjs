import fs from 'node:fs';import{loadDerived,select,finish}from'./selector.mjs';
const m=JSON.parse(fs.readFileSync(new URL('manifest.json',import.meta.url))),b=fs.readFileSync(new URL(m.derived.file,import.meta.url)),d=loadDerived(m,b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));let checks=0,results=[];
for(const r of[150.0001,199.9,250])for(const mode of['finite','hybrid']){
 const s=select(new Float64Array([0,200,r,1e-100,0,0]),1,'q178',mode,d);
 if(s.complete||s.missing!==1||m.codes[s.decision[0]]!=='large-exact'||s.decision[1]!==0)throw Error('large trace incorrectly substituted');checks++;results.push({r,mode,status:'exact fallback'})
}
const cold=select(new Float64Array([0,177,20,1e-100,0,0]),1,'q178','hybrid',d);
if(m.codes[cold.decision[0]]!=='global-representative'||!cold.complete)throw Error('outside finite representative');checks++;
const significant=select(new Float64Array([0,177,20,1,0,0]),1,'q178','hybrid',d);
if(significant.complete||significant.missing!==1)throw Error('outside empirical extrapolation');checks++;
for(const r of[.79,250.1,NaN]){try{select(new Float64Array([0,200,r,1,0,0]),1,'q178','finite',d);throw Error('invalid accepted')}catch(e){if(!String(e).includes('positive finite'))throw e;checks++}}
try{select(new Float64Array([0,200,30,1,0,0,0,200,30,1,0,0]),1,'q178','finite',d);throw Error('duplicate accepted')}catch(e){if(!String(e).includes('duplicate'))throw e;checks++}
fs.writeFileSync(new URL('guard-results.json',import.meta.url),JSON.stringify({scope:'synthetic invalid/boundary guard checks only, not performance or physics',checks,results},null,2)+'\n');console.log(checks)
