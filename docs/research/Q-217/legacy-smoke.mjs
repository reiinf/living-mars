// Re-run original Q21 smoke at a pinned historical UTC, in a fresh external file.
// This does not change the root site, source smoke or any physical model.
import fs from 'node:fs';import os from 'node:os';import path from 'node:path';import assert from 'node:assert/strict';import {fileURLToPath,pathToFileURL} from 'node:url';import {spawnSync} from 'node:child_process';
const here=path.dirname(fileURLToPath(import.meta.url)),root=path.resolve(here,'../../..'),src=path.join(root,'.github/checkpoints/smoke.mjs');
let code=fs.readFileSync(src,'utf8');function once(a,b){assert.equal(code.split(a).length,2,a);code=code.replace(a,b)}
once("from './policy.mjs'","from '"+pathToFileURL(path.join(root,'.github/checkpoints/policy.mjs')).href+"'");
once('createRequire(import.meta.url)',`createRequire(${JSON.stringify(src)})`);
once(" await page.goto(origin+'/living-mars/');", " await page.addInitScript(ts=>{Date.now=()=>ts},Date.parse('2026-12-31T12:00:00.000Z'));\n await page.goto(origin+'/living-mars/');");
const dir=fs.mkdtempSync(path.join(os.tmpdir(),'q217-legacy-')),f=path.join(dir,'smoke.mjs');
try{fs.writeFileSync(f,code);const r=spawnSync(process.execPath,[f,process.argv[2]],{stdio:'inherit',env:process.env});assert.equal(r.status,0)}finally{fs.rmSync(dir,{recursive:true,force:true})}
