/** Promotion seam only: production accepts authenticated Q287 main lineage,
 * never a Q294 shadow ZIP or local Q309 receipt. No caller/activation here. */
import fs from 'node:fs/promises';import path from 'node:path';import assert from 'node:assert/strict';import {sha} from '../../../scripts/produce-checkpoints.mjs';import {reference} from '../../../.github/checkpoints/policy.mjs';import {restoreTrusted,SCHEMA,REPO,WORKFLOW,BRANCH} from '../Q-287/proof.mjs';import {inspectRaw} from '../Q-302/raw-bridge.mjs';
export function productionShape(p){assert.equal(p.schema,SCHEMA);assert.equal(p.repository,REPO);assert.equal(p.workflowPath,WORKFLOW);assert.equal(p.branch,BRANCH);assert.equal(p.runAttempt,1);return true}
/** API+context must come from Q287 actionsContext in the actual future
 * committed main workflow. Q287 checks authenticated run/branch/ancestry,
 * artifact metadata and bytes, and exact canonical engine identity. */
export async function restoreProductionRaw({root,work,api,ctx,now}){
 const r=await restoreTrusted({api,ctx,root,now,work});
 if(r.status==='cold')return {status:'cold-required',reason:r.reason};
 assert.equal(r.status,'warm');productionShape(r.proof);
 const {x,source}=await reference(root,now),pb=await fs.readFile(path.join(r.dir,'proof.json'));
 // Hash here is NOT a self-pinned public file: r.dir was extracted only
 // from authenticated Q287 artifact bytes, already checked by restoreTrusted.
 // This digest seals the verified private extracted bytes for local handoff.
 const v=await inspectRaw({dir:r.dir,proofFile:'proof.json',indexPin:r.manifestSha,proofPin:sha(pb),x,source,now});
 return {status:'warm',latest:{...v,dir:r.dir,meta:{runId:r.runId,artifactId:r.artifactId,artifactDigest:r.artifactDigest,manifestSha256:r.manifestSha,proofSha256:sha(pb),generatedUtc:r.index.generatedUtc,day:r.day}}};
}
