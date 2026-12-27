// Require exact parity for ALL old VII published observations when run on the new modules.
// Uses independent child processes (bounded memory) and a structured physical digest;
// no cache or precomputed states read. node verify-archive.mjs /path/to/active [--active].
import {readFileSync as read,existsSync} from 'node:fs';import path from 'node:path';import {pathToFileURL,fileURLToPath} from 'node:url';
import {spawnSync} from 'node:child_process';import {createHash} from 'node:crypto';import assert from 'node:assert/strict';
const here=fileURLToPath(import.meta.url),base=path.resolve(process.env.LIVING_MARS_ROOT||'mars-live-0918'),dest=path.resolve(process.argv[2]||base);
const sourceHash=path=>createHash('sha256').update(read(path)).digest('hex');
if(process.argv.includes('--digest')){
 const {createWorld,DAY}=await import(pathToFileURL(path.join(dest,'src/world.js'))),spec=JSON.parse(read(path.join(base,'data/world.json')));
 assert.equal(spec.chapters[0].engine,'climate-v7');const w=createWorld(spec),h=createHash('sha256');
 // Fingerprint every observation, including cumulative stocks, chemistry/research flags,
 // local flows, daily next-step labels and all journal entries. Read selected fractions and
 // revisit an earlier instant after the terminal snapshot as well.
 for(let d=0;d<=36525;d++){const s=w.sample(w.epoch+d*DAY);h.update(JSON.stringify(s));h.update('\n');}
 for(const a of [.125,43.72,66.999,69.9999,74.9,1585.5,34000.01,.125]){h.update(JSON.stringify(w.sample(w.epoch+a*DAY)));h.update('\n');}
 console.log(h.digest('hex'));
}else{
 const hash=dir=>{const z=spawnSync(process.execPath,['--max-old-space-size=700',here,dir,'--digest'],{encoding:'utf8'});if(z.status!==0)throw Error(z.stderr||z.signal||'digest failed');return z.stdout.trim();};
 const oldHash=hash(base),sameVII=hash(dest);assert.equal(oldHash,sameVII,'VII history changed under new code');
 const candidate=JSON.parse(read(path.join(dest,'data/world-v8-candidate.json'))),active=JSON.parse(read(path.join(dest,'data/world.json')));
 const activeVIII=active.historyRevision==='co2-dry-reference-genesis-v1';
 if(activeVIII||process.argv.includes('--active'))assert.deepEqual(active,candidate,'physics in active file must match independently verified fixture');
 const shaQ=sourceHash(path.join(dest,'data/observation-clock.json'));assert.equal(shaQ,sourceHash(path.join(base,'data/observation-clock.json')),'clock modified');
 console.log(JSON.stringify({reference:'c501226e / VII re-evaluated in old and new world.js',completeIntegerFramesPerPass:36526,
  extraFractionalOrRepeatedFrames:8,fullOldAndNewObservationSha256:oldHash,oldVIIUnchanged:true,
  candidateFileSha:sourceHash(path.join(dest,'data/world-v8-candidate.json')),activeFileSha:sourceHash(path.join(dest,'data/world.json')),activeMatchesValidatedVIII:activeVIII,
  clockUnchanged:true},null,2));
}
