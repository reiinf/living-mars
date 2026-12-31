import fs from 'node:fs';import{Direct}from'./direct.mjs';
const kernel=new Direct(),input=JSON.parse(process.argv[2]),rows=[];
for(const r of input){const p='/tmp/q190-direct/'+r.id,b=fs.readFileSync(p+'.bin'),v=new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength)),old=fs.readFileSync(p+'-mom.bin'),ref=new Float64Array(old.buffer.slice(old.byteOffset,old.byteOffset+old.byteLength)),start=performance.now(),ct=process.cpuUsage(),a=kernel.broadband(v,r.fine,false),cpu=process.cpuUsage(ct),wall=performance.now()-start;let err=0;for(let i=0;i<111;i++){err=Math.max(err,Math.abs(a.moment[i]-ref[i]));if(Math.abs(a.moment[i]-ref[i])>1e-8+1e-7*Math.abs(ref[i]))throw Error('parity')}
 rows.push({id:r.id,cpuMs:(cpu.user+cpu.system)/1000,wallMs:wall,maxAbs:err,scratchBytes:a.scratchBytes});
}
console.log(JSON.stringify(rows))
