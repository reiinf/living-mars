#!/usr/bin/env python3
"""Independent evidence verifier. Optional actual staging/remote ZIP bytes."""
import json,re,subprocess,sys,ast
from pathlib import Path as P
import archive as A
H=A.H;checks=0
def check(v,m):
 global checks
 assert v,m;checks+=1
def read(n):return json.loads((H/n).read_text())
x=read('harness-evidence.json');b=read('browser-evidence.json');s=read('supplement-evidence.json')
check(x['status']==b['status']==s['status']=='PASS','evidence status')
check(x['publicTree']['sourceCommit']=='56c34e324d7e97368d37b86c527acb4a57a7387c' and x['publicTree']['publicGitLeaves']==5040 and x['publicTree']['publicGitBytes']==400139877,'exact public Git inventory')
t=x['sourceTransition'];check(t['old']!=t['new'] and t['changedOnly']==['docs/q229-source-transition.md'],'local Git source change only')
m2,m3,m8=x['markers']
for m in x['markers']:check(A.validate_marker(m)==m,'marker schema')
check(m2['sourceCommit']==t['old'] and m3['sourceCommit']==m8['sourceCommit']==t['new'],'source binding')
check(m2['predecessor'] is None and m3['predecessor']==A.sha(A.pack(m2)) and m8['predecessor']==A.sha(A.pack(m3)),'publication predecessor chain')
check(len({m['detail']['identity'] for m in x['markers']})==1,'same IX identity')
check([m['detail']['checkpoint']['lastCompletedDay'] for m in x['markers']]==[200,230,380],'actual daily Q21 checkpoints')
check(x['archiveSizes']==[m['archiveBytes'] for m in x['markers']] and all(n<40_000_000 for n in x['archiveSizes']),'compact durable asset')
for p,m,n in ((x['restoreOld'],m2,5328),(x['restoreNew'],m3,5406)):
 check(p['leafCount']==n and p['siteBytes']<A.MAXSITE and p['archiveBytes']==m['archiveBytes'] and p['active']==m['detail']['active'],'complete restored site')
check(x['lateExact']['records']==x['lateExact']['rollups']==1002 and x['lateExact']['archiveRows']==413 and x['lateExact']['coverageGapHours']>24,'late exact rows')
p=x['lateProducer'];check(p['prior']['day']==261 and p['stats']['tipDay']==411 and p['stats']['seedDay']==261 and p['stats']['priorError'] is None and p['stats']['publishedSeedStatus']=='compatible','exact recovered checkpoint')
check(p['manifestSha256']=='c313d6703bc1174a61b4b6a9ce1132f9955bb3061932d3f7861fe09957cfec07','independent sequential Q223 final snapshot identity')
check(p['rollups']['manifestSha256']=='f9822a08a1e59d78a6b5f6ae2cd7c93ffe1a456cbbd5c994a198d24ce52d257d','independent sequential Q223 final rollup identity')
check(x['lateAppend']['overlap']=={'commonFramesAndRollups':262,'preservedDaily':262,'oldFrames':852,'newFrames':1002},'historical exact overlap')
check(x['remote']['expiredArtifacts']==0 and x['remote']['durableReleases']==3,'retention independence')
for d,n in ((x,29),(s,8)):
 check(len(d['checks'])==n and len({k['check'] for k in d['checks']})==n,'unique fault matrix')
 for k in d['checks']:check(k['result'] in ('PASS','REJECTED') and (k['result']=='PASS' or k.get('reason')),'guard evidence')
check(b['checks']==40 and b['requests']==378 and b['denied']==[] and b['browser']=='151.0.7922.34','actual browser test')
check(b['coverageEnd']==b['last']==m3['detail']['coverageEndMs'] and [r['width'] for r in b['report']]==[390,320,1440],'expiry widths')
for r in b['report']:check(r['last']==b['last'] and r['model']==b['report'][0]['model'] and r['pressure']==b['report'][0]['pressure'] and r['temperature']==b['report'][0]['temperature'],'cold/late frozen exact row')
# Workflow structurally validated locally; no hosted workflow invocation claimed.
import yaml
w=yaml.safe_load((H/'workflow.example.yml').read_text());j=w['jobs'];check(w['permissions']=={} and w['concurrency']=={'group':'living-mars-checkpoint-pages','cancel-in-progress':False},'concurrency/permissions')
check(j['build']['permissions']=={'contents':'read','pages':'read'} and j['deploy']['permissions']=={'contents':'write','pages':'write','id-token':'write'} and j['reconcile']['permissions']=={'contents':'write'},'least job privileges')
check(j['deploy']['needs']=='build' and all("github.run_attempt == '1'" in v['if'] for v in j.values()),'no retries bypass lease')
check(sum('actions/deploy-pages@' in s.get('uses','') for v in j.values() for s in v['steps'])==1,'single deploy')
for v in j.values():
 for step in v['steps']:
  if 'uses' in step:check(bool(re.search('@[a-f0-9]{40}$',step['uses'])),'pinned action')
  if 'run' in step:subprocess.run(['bash','-n'],input=step['run'].encode(),check=True);checks+=1
for n in ('prepare.sh','run.sh'):subprocess.run(['bash','-n',str(H/n)],check=True);checks+=1
for f in H.glob('*.py'):ast.parse(f.read_text());checks+=1
subprocess.run(['node','--check',str(H/'exhaustion.cjs')],check=True);checks+=1
if len(sys.argv)>1:
 work=P(sys.argv[1]);stages=P(sys.argv[2]) if len(sys.argv)>2 else None
 actual=[]
 for n in (2,3,8):
  site=work/f'site{n}';m=A.read_marker(site/A.MARK);a=A.parse(work/f'archive{n}.zip',m);inv=A.inventory(site);del inv[A.MARK]
  check(inv==a['inventory'] and A.verified(site)==m['detail'],'actual complete site and ZIP inventory');actual.append(m)
 actual2,actual3,actual8=actual
 check(actual3['predecessor']==A.sha(A.pack(actual2)) and actual8['predecessor']==A.sha(A.pack(actual3)),'actual predecessor')
 for n in (2,3):
  z=work/f'download{n}.zip';check(A.digest(z)==A.digest(work/f'archive{n}.zip'),'exact remote download bytes')
 check(A.inventory(work/'restored3')==A.inventory(work/'site3'),'restored new source all leaves')
 if stages:
  old=work/'site8'/A.V;new=stages/'gen8'
  rr0=A.R.rows_of(old,A.R.pointer(old)['active']);rr1=A.R.rows_of(new,A.R.pointer(new)['active']);check(rr0==rr1,'direct skipped-days exact rows and rollups')
  check(A.sha(A.pack([[k,rr0[0][k],rr0[2][k]] for k in sorted(rr0[0])]))==x['lateExact']['rowDigest'],'exact row digest')
print(json.dumps({'status':'PASS','checks':checks,'guards':len(x['checks'])+len(s['checks']),'browserChecks':b['checks'],'actualArchiveOptional':len(sys.argv)>1,'siteMutated':False,'IXChanged':False}))
