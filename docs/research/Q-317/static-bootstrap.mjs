/** Reconstructed Q317: build-time projected snapshot, immutable release only.
 * No solver import, no invented physical state. The original source template
 * remains unchanged; generated HTML is an exact deterministic transform. */
import fs from 'node:fs';
import {createHash} from 'node:crypto';
import {gzipSync,brotliCompressSync} from 'node:zlib';
const sha=b=>createHash('sha256').update(b).digest('hex');
const need=(v,m)=>{if(!v)throw Error(m)};
const hex=s=>typeof s==='string'&&/^[a-f0-9]{64}$/.test(s);
const safeInt=Number.isSafeInteger;
function bytes(x){if(Buffer.isBuffer(x)||x instanceof Uint8Array)return Buffer.from(x);if(typeof x==='string'&&fs.existsSync(x))return fs.readFileSync(x);if(typeof x==='string')return Buffer.from(x);throw Error('expected bytes/path');}
function pin(p,expected,name){need(hex(expected),name+' pin');const b=bytes(p);need(sha(b)===expected,name+' SHA');return b;}
function json(b){return JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(b))}
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
function date(s){const t=Date.parse(s);need(safeInt(t)&&new Date(t).toISOString()===s,'UTC format');return t;}
const finiteSample=s=>s&&[s.temp,s.pressure,s.wet,s.living,s.oxygenPct].every(Number.isFinite)&&Array.isArray(s.sites)&&Number.isSafeInteger(s.day)&&typeof s.stage==='number';
export function packetFromReady({readyPath,readyPin,expectedRowSha,expectedIdentity,expectedProjectedRowsSha,descriptorPath,descriptorPin,now}){
 need(safeInt(now),'clock');need(hex(expectedRowSha)&&hex(expectedIdentity)&&hex(expectedProjectedRowsSha),'expected hashes');
 const d=json(pin(descriptorPath,descriptorPin,'descriptor')),r=json(pin(readyPath,readyPin,'ready'));
 need(d.schema==='living-mars-rollover-release-v1'&&d.workerProtocol==='living-mars-current-prime-v1'&&d.identity===expectedIdentity&&d.projectedRowsSha256===expectedProjectedRowsSha&&/^[a-f0-9]{40}$/.test(d.sourceCommit),'descriptor identity');
 const m=r.meta,c=r.current;need(r.type==='ready'&&m&&c&&m.identitySha256===d.identity&&m.sourceCommit===d.sourceCommit&&m.generatedUtc===d.generatedUtc&&r.stats?.failed===false&&c.interval&&c.windows&&m.presentationProjection?.projectedRowsSha256===d.projectedRowsSha256&&same(m.coverage,d.coverage),'worker metadata');
 need(date(d.generatedUtc)<=now&&safeInt(c.utcMs)&&safeInt(c.modelMs)&&safeInt(d.coverage?.endUtcMs)&&c.utcMs<=Math.min(now,d.coverage.endUtcMs)&&(!safeInt(d.coverage.startUtcMs)||c.utcMs>=d.coverage.startUtcMs)&&(!safeInt(d.coverage.startModelMs)||c.modelMs>=d.coverage.startModelMs)&&(!safeInt(d.coverage.endModelMs)||c.modelMs<=d.coverage.endModelMs),'elapsed frame');
 need(sha(JSON.stringify(c))===expectedRowSha,'projected row SHA');need(finiteSample(c.s),'sample shape');
 const packet={schema:'living-mars-static-bootstrap-v1',scope:'verified Q308 immutable release',descriptorSha256:descriptorPin,identity:d.identity,sourceCommit:d.sourceCommit,projectedRowsSha256:d.projectedRowsSha256,generatedUtc:d.generatedUtc,coverage:d.coverage,utcMs:c.utcMs,observedUtc:new Date(c.utcMs).toISOString(),modelMs:c.modelMs,rowSha256:expectedRowSha,sampleSha256:sha(JSON.stringify(c.s)),s:c.s};
 need(Buffer.byteLength(JSON.stringify(packet))<=64000,'bootstrap budget');return packet;
}
function safeJson(p){return JSON.stringify(p).replace(/</g,'\\u003c').replace(/>/g,'\\u003e').replace(/&/g,'\\u0026').replace(/\u2028/g,'\\u2028').replace(/\u2029/g,'\\u2029');}
export function generate({template,templatePin,packet}){
 const t=pin(template,templatePin,'template'),text=new TextDecoder('utf-8',{fatal:true}).decode(t);
 need(packet?.schema==='living-mars-static-bootstrap-v1'&&packet.scope==='verified Q308 immutable release'&&finiteSample(packet.s)&&sha(JSON.stringify(packet.s))===packet.sampleSha256&&hex(packet.rowSha256)&&hex(packet.descriptorSha256),'packet');
 need(text.split('</head>').length===2&&!text.includes('id="q317-bootstrap-data"'),'template anchor');
 const raw=safeJson(packet),dataSha=sha(raw),script=fs.readFileSync(new URL('./static-inline.js',import.meta.url),'utf8');need(!/<\/script/i.test(script),'unsafe script');
 const block='<script type="application/json" id="q317-bootstrap-data" data-sha256="'+dataSha+'">'+raw+'</script>\n<script>'+script+'</script>\n';
 const out=Buffer.from(text.replace('</head>',block+'</head>'));const outSha=sha(out),gzipBytes=gzipSync(out).length,sourceGzipBytes=gzipSync(t).length;
 const receipt={schema:'q317-static-bootstrap-receipt-v1',status:'PASS',sourceTemplateSha256:templatePin,templateSha256:templatePin,generatedHtmlSha256:outSha,outputSha256:outSha,htmlSha256:outSha,bootstrapDataSha256:dataSha,inlineSha256:dataSha,descriptorSha256:packet.descriptorSha256,rowSha256:packet.rowSha256,sampleSha256:packet.sampleSha256,modelMs:packet.modelMs,utcMs:packet.utcMs,observedUtc:packet.observedUtc,packetBytes:Buffer.byteLength(raw),sourceBytes:t.length,bytes:out.length,generatedBytes:out.length,addedBytes:out.length-t.length,sourceGzipBytes,gzipBytes,addedGzipBytes:gzipBytes-sourceGzipBytes,brotliBytes:brotliCompressSync(out).length};return {out,receipt};
}
export function verifyGenerated(opts,generatedPath){const {out,receipt}=generate(opts);need(out.equals(bytes(generatedPath)),'generated HTML mismatch');return receipt;}
