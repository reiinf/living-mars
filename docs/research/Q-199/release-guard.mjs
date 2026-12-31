import {guardRelease} from './pipeline.mjs';
const candidate=JSON.parse(process.env.CANDIDATE_GUARD||'null');
if(!candidate)throw Error('missing candidate guard');
const result=await guardRelease({candidate,expectedPreviousSHA:process.env.PREDECESSOR==='absent'?null:process.env.PREDECESSOR,expectedHead:process.env.GITHUB_SHA,currentHead:process.env.CURRENT_HEAD});
console.log(JSON.stringify(result));
