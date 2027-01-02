/** Extract exact approved Q316 inline reference bytes from current root HTML.
 * No generated art, no network. */
import fs from 'node:fs';import assert from 'node:assert/strict';import {createHash} from 'node:crypto';
const [source,out]=process.argv.slice(2),s=fs.readFileSync(source,'utf8');
const x=s.match(/<img id="q316-preview"[^>]+src="data:image\/webp;base64,([A-Za-z0-9+/=]+)"/g);assert(x?.length===1,'Q316 approved preview anchor');
const b=Buffer.from(x[0].split('base64,')[1].slice(0,-1),'base64');assert.equal(b.subarray(0,4).toString(),'RIFF');assert.equal(b.subarray(8,12).toString(),'WEBP');
assert.equal(createHash('sha256').update(b).digest('hex'),'35f7c83bba068e43bdd37dc28c46f5a4b21e802db9cebe2e7118afaa644f7894');
fs.writeFileSync(out,b,{flag:'wx'});
