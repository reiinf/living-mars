/** Optional read-only preflight BEFORE an separately approved actual branch push.
 * This performs no branch creation, workflow invocation, deployment or write.
 */
import assert from 'node:assert/strict';
import {apiClient} from './shadow-proof.mjs';
import {preflight} from './shadow-policy.mjs';
assert.equal(process.argv.length,5,'usage: preflight.mjs ROOT SERIES APPROVED_BASE_SHA (GH_TOKEN read-only)');
const [root,series,baseSha]=process.argv.slice(2);
const api=apiClient({token:process.env.GH_TOKEN});
console.log(JSON.stringify(await preflight({root,api,series,baseSha})));
