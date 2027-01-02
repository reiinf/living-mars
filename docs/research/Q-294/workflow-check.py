"""Static nonactivation, permissions, source trigger, artifact and resource checks.
Requires PyYAML for this local audit only; shadow workflow does not import it.
"""
import yaml,pathlib,subprocess,hashlib,json,re
P=pathlib.Path(__file__).resolve().parent
R=P.parents[2]
LIVE=R/'.github/workflows/checkpoint-pages.yml'
example=P/'shadow.example.yml'
d=yaml.safe_load(example.read_text());a=yaml.safe_load(LIVE.read_text());checks=[]
def ck(x,name):
 assert x,name;checks.append(name)
ck(d['on']=={'push':{'branches':['mars-shadow/q294-*'],'paths':['docs/research/Q-294/shadow-request.json']}},'branch push/request only')
ck(a['on']['push']['branches']==['main'],'live push main only')
ck('github.ref == \'refs/heads/main\'' in a['jobs']['build']['if'],'live build main guard')
ck(hashlib.sha256(LIVE.read_bytes()).hexdigest()=='4842119ce5dbf0f8bb050f26c4fb505c9533347385518a5decbf360d7a16f500','pinned live workflow SHA')
ck(subprocess.check_output(['git','-C',str(R),'ls-tree','--name-only','HEAD:.github/workflows']).decode().splitlines()==['checkpoint-pages.yml'],'actual active workflow inventory')
ck(d['permissions']=={},'default no permissions')
ck(set(d['jobs'])=={'build','roundtrip'},'only build and roundtrip, no deploy')
ck(d['concurrency']['cancel-in-progress'] is False and 'q294-shadow' in d['concurrency']['group'],'separate concurrency group')
for name,j in d['jobs'].items():
 ck(j['runs-on']=='ubuntu-24.04',name+' standard public runner')
 ck(j['timeout-minutes']<=(12 if name=='build' else 5),name+' bounded runner time')
 ck(j['permissions']=={'contents':'read','actions':'read','pages':'read'},name+' read-only scopes')
 for step in j['steps']:
  if 'uses' in step:ck(bool(re.fullmatch(r'actions/(checkout|setup-node|upload-artifact)@[a-f0-9]{40}(?:\s*#.*)?',step['uses'])),name+' immutable approved action')
  if 'run' in step:
   ck(not re.search(r'\b(git\s+push|gh\s+workflow\s+run|deploy-pages|upload-pages-artifact|curl\s+.*-X\s+(POST|PATCH|DELETE))\b',step['run']),name+' no deployment/ref/API write command')
steps=d['jobs']['build']['steps'];up=[s for s in steps if 'actions/upload-artifact@' in s.get('uses','')]
ck(len(up)==1,'only one isolated artifact upload')
with_=up[0]['with'];ck(with_['path']=='${{ runner.temp }}/shadow-bundle/proof','proof only, never site')
ck(with_['retention-days']==3 and with_['overwrite'] is False and with_['archive'] is True and with_['include-hidden-files'] is False,'short retention/immutable ZIP')
ck(up[0]['if']=='steps.plan.outputs.run_build == \'true\'','explicit skip upload guard')
ck('cancel-probe' in steps[-1]['if'] and 'sleep 60' in steps[-1]['run'] and 'exit 1' in steps[-1]['run'],'bounded cancel/fail-closed')
ck(d['jobs']['roundtrip']['needs']=='build' and 'cancel-probe' in d['jobs']['roundtrip']['if'],'roundtrip only successful build and not cancellation')
ck(d['jobs']['roundtrip']['steps'][-1]['env']['EXPECTED_ARTIFACT_DIGEST']=='${{ needs.build.outputs.artifact_digest }}','roundtrip upload-output pin')
ck(d['jobs']['roundtrip']['steps'][-1]['env']['EXPECTED_PROOF_SHA']=='${{ needs.build.outputs.proof_sha }}','roundtrip independently sealed proof pin')
ck('workflow_dispatch' not in d['on'] and 'schedule' not in d['on'],'no default-branch dispatch or background auto-runs')
receipt={'status':'PASS','checks':len(checks),'details':checks,'exampleSha256':hashlib.sha256(example.read_bytes()).hexdigest(),'liveWorkflowSha256':hashlib.sha256(LIVE.read_bytes()).hexdigest()}
(P/'workflow-results.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt['status'],receipt['checks'])
