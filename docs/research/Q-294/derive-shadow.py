"""Generate the branch-only namespace fork from the exact published Q287 core.
No runtime rewriting; the derived source is committed and byte checked.
"""
import pathlib,hashlib,sys
P=pathlib.Path(__file__).resolve().parent
def sha(data):return hashlib.sha256(data).hexdigest()
SOURCE=P.parent/'Q-287/proof.mjs'
ARCHIVE=P.parent/'Q-287/archive.py'
EXPECTED_PROOF='bd6d66cc176ce38af278cfb3688b5aa0c76a7742fc1debab8f91a0a21c2b94fa'
EXPECTED_ARCHIVE='fc0182324a2978fb26dbf5f31941c21d671677f1b5219fc5fe01f97afe9c2d18'
assert sha(SOURCE.read_bytes())==EXPECTED_PROOF and sha(ARCHIVE.read_bytes())==EXPECTED_ARCHIVE
s=SOURCE.read_text()
def replace(a,b,n=1):
 global s
 assert s.count(a)==n,(a,s.count(a),n)
 s=s.replace(a,b)
replace('/** Q287 candidate, intentionally NOT active workflow. Prior trust derives from','/** Q294 audited Q287 shadow fork, NOT active workflow. Prior trust derives from')
replace("import {replayDaily} from './daily.mjs';","import {replayDaily} from '../Q-287/daily.mjs';\nimport {deriveShadowContext,validateShadowContext} from './shadow-policy.mjs';")
replace("WORKFLOW='.github/workflows/checkpoint-pages.yml', BRANCH='main', SCHEMA='living-mars-checkpoint-proof-v1'","WORKFLOW='.github/workflows/checkpoint-proof-shadow.yml', SCHEMA='living-mars-checkpoint-shadow-v1'")
replace("new Set(['push','schedule','workflow_dispatch'])","new Set(['push'])")
replace('MAX_ZIP=96*1024*1024,MAX_TOTAL=256*1024*1024,MAX_PROOF=16*1024*1024','MAX_ZIP=4*1024*1024,MAX_TOTAL=32*1024*1024,MAX_PROOF=2*1024*1024,MAX_DAYS=2000')
replace("const artifactName=n=>SCHEMA+'-'+n;","export const artifactName=(n,ctx)=>{validateShadowContext(ctx);return SCHEMA+'-'+ctx.series+'-'+n};")
replace("'.github/checkpoints/policy.mjs'", "'docs/research/Q-294/derive-shadow.py','docs/research/Q-294/shadow-proof.mjs','docs/research/Q-294/shadow-archive.py','docs/research/Q-294/shadow-policy.mjs','docs/research/Q-294/preflight.mjs','docs/research/Q-294/shadow-run.mjs','docs/research/Q-294/shadow-verify.mjs','docs/research/Q-294/shadow.example.yml','.github/workflows/checkpoint-pages.yml','.github/checkpoints/policy.mjs'")
replace('r.head_branch===BRANCH','r.head_branch===ctx.branch')
replace('b.head_branch===BRANCH','b.head_branch===ctx.branch')
replace('proof.branch===BRANCH','proof.branch===ctx.branch&&proof.series===ctx.series&&proof.baseSha===ctx.baseSha&&[1,2].includes(proof.compatEpoch)')
replace('branch:BRANCH,runId:ctx.runId','branch:ctx.branch,series:ctx.series,baseSha:ctx.baseSha,compatEpoch:ctx.compatEpoch,runId:ctx.runId')
replace('artifactName(r.id)','artifactName(r.id,ctx)',3)
replace("'/runs?branch=main&status=success&per_page=50'","'/runs?branch='+encodeURIComponent(ctx.branch)+'&status=success&per_page=20'")
replace('listing.workflow_runs.length<=50','listing.workflow_runs.length<=20')
start=s.index('export async function actionsContext(')
end=s.index('function artifactShape(',start)
s=s[:start]+'''export async function actionsContext(root,api,env=process.env,now=Date.now()){
 return deriveShadowContext({root,api,env,now,remoteTrust});
}
'''+s[end:]
replace("must(rel.startsWith('/repos/'+REPO+'/')&&","must((rel==='/repos/'+REPO||rel.startsWith('/repos/'+REPO+'/'))&&")
replace('function baseRun(','export function baseRun(')
replace('function artifactShape(','export function artifactShape(')
replace("created<=time(r.updated_at)&&expires>created,'artifact creation time'","created<=time(r.updated_at)&&expires>created&&expires-created<=3*86400000+1000,'artifact creation/retention time'")
replace('async function inspectProof(','export async function inspectProof(')
replace("must(history.length===b.index.lastCompletedDay+1,'missing daily route');","must(history.length===b.index.lastCompletedDay+1&&b.index.lastCompletedDay<=MAX_DAYS,'missing or oversized daily route');")
replace("must(Array.isArray(history)&&history.length===m.lastCompletedDay+1,'incomplete daily path history');","must(Array.isArray(history)&&history.length===m.lastCompletedDay+1&&m.lastCompletedDay<=MAX_DAYS,'incomplete or oversized daily path history');")
replace("return {status:'warm',dir,proof,index:m,indexBytes:ib,history,day:m.lastCompletedDay,manifestSha:sha(ib),artifactId:a.id,artifactDigest:a.digest,runId:r.id};","""if(proof.compatEpoch!==ctx.compatEpoch)return {status:'cold',reason:'shadow compatibility epoch mismatch (canonical bytes verified)',incompatible:{runId:r.id,artifactId:a.id,manifestSha:sha(ib),compatEpoch:proof.compatEpoch}};
 return {status:'warm',dir,proof,index:m,indexBytes:ib,history,day:m.lastCompletedDay,manifestSha:sha(ib),artifactId:a.id,artifactDigest:a.digest,runId:r.id};""")
replace("path.join(SELF,'archive.py')","path.join(SELF,'shadow-archive.py')")
replace("const work=await fs.mkdtemp(path.join(parent,'.q287-'));","""validateShadowContext(ctx);
 const opening=await reference(root,now),target=Math.floor((opening.x.clock.modelAtUtc(now)-opening.x.epoch)/86400000);
 must(target>=0&&target<=MAX_DAYS,'shadow model-day budget exceeded before simulation');
 const work=await fs.mkdtemp(path.join(parent,'.q294-shadow-'));""")
replace("coldReason:prev.status==='cold'?prev.reason:null","coldReason:prev.status==='cold'?prev.reason:null,incompatible:prev.incompatible??null")
# Validate branch/series context before any API use, even when called in local QA.
replace("must(time(ctx.startedUtc)<=now,'current run starts in future');","validateShadowContext(ctx);must(time(ctx.startedUtc)<=now,'current run starts in future');")
a=ARCHIVE.read_text()
for old,new in [('MAX_TOTAL=256*1024*1024','MAX_TOTAL=32*1024*1024'),('MAX_FILES=36528','MAX_FILES=2003'),("'proof.json':16*1024*1024","'proof.json':2*1024*1024")]:
 assert a.count(old)==1
 a=a.replace(old,new)
for f,content in [('shadow-proof.mjs',s),('shadow-archive.py',a)]:
 out=P/f
 if '--check' in sys.argv:assert out.read_text()==content,f+' is not exact generated fork'
 else:out.write_text(content)
print('Q294 shadow source parity PASS (Q287 exact source SHA)')
