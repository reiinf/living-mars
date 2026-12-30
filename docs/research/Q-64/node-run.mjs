import {readFile,writeFile} from 'node:fs/promises';import {createHash} from 'node:crypto';import {unpack,Solver,compare} from './model.mjs';
const expected={valles:'6c9fd0042d67b1906bd414dc3d6a14e2417d08fe9c78c73e710eb780d29545f9',hellas:'4814e582488095f4b745c1e185a796200ec54ee91d391b4e2771d70f8c20a039'};
const dir=process.argv[2],out={runtime:process.version,v8:process.versions.v8,sites:{}};
for(const site of ['valles','hellas']){
 const b=await readFile(dir+'/'+site+'.bin');if(createHash('sha256').update(b).digest('hex')!==expected[site])throw Error('Fixture hash mismatch');const x=unpack(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));
 const r=new Solver(x).run(); const cmp=compare(r,x.reference,x.initial,x.mask);
 out.sites[site]={...r,...cmp,fixture_sha256:createHash('sha256').update(b).digest('hex'),final_sha256:createHash('sha256').update(new Uint8Array(r.final.buffer)).digest('hex')};delete out.sites[site].final;
 console.log(site,r.seconds,cmp);
}
await writeFile(process.argv[3],JSON.stringify(out,null,2)+'\n');
