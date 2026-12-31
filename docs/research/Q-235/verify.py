#!/usr/bin/env python3
"""Independent compact and optional actual Q235 archive verification."""
import sys,json,gzip,re,ast,subprocess
from pathlib import Path as P
H=P(__file__).resolve().parent;sys.path.insert(0,str(H.parent/'Q-229'))
import archive as A
checks=0
def check(v,m):
 global checks
 assert v,m;checks+=1
def r(n):return json.loads((H/n).read_text())
x=r('hosted-evidence.json');f=r('source-fetch-evidence.json');e=r('exhaustion-evidence.json');pre=r('preliminary-playback.json');b=json.loads(gzip.decompress((H/'playback-evidence.json.gz').read_bytes()))
check(x['status']==f['status']==e['status']==b['status']==pre['status']=='PASS','all proof status')
s=x['source'];check(s['old']=='bbe900b878466704ef78cd122006e8214a5573f0' and s['new']=='c81234c296ab32ebd7cf55e59cddad7ee0efe661','actual source commits')
check(s['oldTree']!=s['newTree'] and s['oldPhysics']==s['newPhysics']=='c0e7dab77ee6a877de4a9f7a6d3be8c13fd7e07d','source tree & IX identity')
check(len(s['changedPaths'])==55 and all(n.startswith('docs/research/Q-233/') or n=='BACKLOG.md' for n in s['changedPaths']),'docs-only source diff')
check([v['files'] for v in x['rootInventories']]==[5623,5677] and [v['bytes'] for v in x['rootInventories']]==[457511041,462719380],'actual full Git roots')
check(len(x['checks'])==31 and len({c['check'] for c in x['checks']})==31,'transaction matrix')
for c in x['checks']:check(c['result'] in ('PASS','REJECTED') and (c['result']=='PASS' or c.get('reason')),'guard evidence')
check(x['transport']['realGitHubWrites']==f['realRemoteWrites']==0 and x['transport']['durableReleases']==3 and x['transport']['expiredArtifacts']==0,'no real writes or temporary dependency')
check(x['transport']['localHTTPRequests']==162 and x['transport']['localHTTPBytes']==325139674,'actual HTTP readback')
for c,want in zip(f['checks'],('PASS','REJECTED')):check(c['result']==want and c['shallow'] and c['refWrites']==0 and c['actual']==s['old'],'bounded real Git tag fetch')
ar=x['archives'];check(len(ar)==3,'three durable archives')
m1,m2,m8=[v['marker'] for v in ar]
for v,n,m,rs in zip(ar,(1,2,8),(m1,m2,m8),(x['restore1'],x['restore2'],x['restore8'])):
 check(A.validate_marker(m)==m and v['sha256']==m['archiveSha256'] and v['bytes']==m['archiveBytes']==rs['archiveBytes'],'archive immutable marker')
 check(v['siteFiles']==rs['leafCount'] and v['siteBytes']==rs['siteBytes'] and m['detail']['active']==rs['active'],'full exact restored site')
check([m['sourceCommit'] for m in (m1,m2,m8)]==[s['old'],s['new'],s['new']],'retained Git source identity')
check(m1['predecessor'] is None and m2['predecessor']==A.sha(A.pack(m1)) and m8['predecessor']==A.sha(A.pack(m2)),'archive predecessor')
check(len({m['detail']['identity'] for m in (m1,m2,m8)})==1 and [m['detail']['checkpoint']['lastCompletedDay'] for m in (m1,m2,m8)]==[170,200,380],'unchanged world and daily checkpoint')
check([v['frames'] for v in (x['cold'],x['warm'],x['late'])]==[792,822,1002] and x['late']['rollups']==1002 and x['late']['archiveRows']==413,'exact frames/rollups')
check(x['late']['manifest']=='c313d6703bc1174a61b4b6a9ce1132f9955bb3061932d3f7861fe09957cfec07' and x['late']['rowDigest']=='bd4bc169d1ac07d16f40330329481e933e569260948bacf443490b5057d6b958','independent sequential parity')
check(x['producer8']['prior']['day']==231 and x['producer8']['stats']['tipDay']==411 and x['producer8']['stats']['priorError'] is None and x['producer8']['rollups']['manifestSha256']=='f9822a08a1e59d78a6b5f6ae2cd7c93ffe1a456cbbd5c994a198d24ce52d257d','late restored exact checkpoint')
check(x['late']['gapHours']>118 and x['late']['historicalOverlap']=={'commonFramesAndRollups':232,'preservedDaily':232,'oldFrames':822,'newFrames':1002},'missed schedule catch-up no loss')
check(x['priorPins']['preservedExact'] and x['priorPins']['oldEdition']==m1['detail']['active'] and x['late']['preservedWarmEdition']==m2['detail']['active'],'immutable prior URL/pins')
check(x['pagesArtifact']['files']==ar[1]['siteFiles'] and x['pagesArtifact']['tarBytes']>=ar[1]['siteBytes'] and x['control']['markerSha256']==A.sha(A.pack(m2)) and x['control']['zipSha256']==m2['archiveSha256'],'actual Pages artifact and detached control')
st=x['storage'];check(st['lastArchiveBytes']==ar[-1]['bytes'] and st['fixed30DaysBytes']==30*ar[-1]['bytes'] and st['fixed365DaysBytes']==365*ar[-1]['bytes'] and st['pages1GBRemainingBytes']==1_000_000_000-ar[-1]['siteBytes'],'storage arithmetic')
check(st['maxCap30DaysBytes']==A.MAXZIP*30 and st['maxCap365DaysBytes']==A.MAXZIP*365 and st['siteMaxBudget']==A.MAXSITE and st['actualGrowthNotLinearForecast'],'budget bound')
check(b['checks']==79 and b['requests']==249 and b['denied']==[] and b['browser']=='151.0.7922.34','real recovered browser')
check(e['checks']==40 and e['requests']==378 and e['denied']==[] and e['last']==m2['detail']['coverageEndMs'],'actual expiry freeze')
check(pre['checks']==11 and pre['denied']==[],'preliminary no solver')
for report in b['report']:
 sw=report['swap'];check(report['played']['model']>report['pre']['utc'] and sw['oneFrame'] and sw['previous']==m2['detail']['active'] and sw['active']==m8['detail']['active'] and sw['compare']==report['pre']['compare'],'preserved A/B, timelapse and single frame')
 check(sw['oldPins']==report['opening']['framePins'] and sw['currentUtc']>sw['oldCoverage'] and sw['oldCoverage']==m2['detail']['coverageEndMs'],'old pins and exact new realtime')
check([r['width'] for r in b['report']]==[390,320,1440] and [r['width'] for r in e['report']]==[390,320,1440],'3 widths')
# Structural inactive hosted workflow changes, not automated production deploy.
import yaml
w=yaml.safe_load((H/'workflow.example.yml').read_text());q=yaml.safe_load((H.parent/'Q-229/workflow.example.yml').read_text());j=w['jobs']
check(w['permissions']=={} and w['concurrency']==q['concurrency'],'same concurrency/permissions')
check(j['build']['steps'][0]['with']['fetch-depth']==1 and j['build']['steps'][0]['with']['fetch-tags'] is False,'shallow source')
check(j['deploy']==q['jobs']['deploy'] and j['reconcile']==q['jobs']['reconcile'],'untouched Q229 deploy and confirm')
check(sum('actions/deploy-pages@' in s.get('uses','') for v in j.values() for s in v['steps'])==1,'one deploy')
for v in j.values():
 for z in v['steps']:
  if 'uses' in z:check(bool(re.search('@[a-f0-9]{40}$',z['uses'])),'pinned action')
  if 'run' in z:subprocess.run(['bash','-n'],input=z['run'].encode(),check=True);checks+=1
p=(H/'prepare.sh').read_text();check('Q-235' in p and '"$q235/build.py"' in p and '"$q235/playback.cjs"' in p and '"$q235/fetch-source.sh"' in p and 'date -u' in p and 'gh release create' not in p,'build-readonly pipeline')
for path in H.glob('*.sh'):subprocess.run(['bash','-n',str(path)],check=True);checks+=1
for path in H.glob('*.py'):ast.parse(path.read_text());checks+=1
subprocess.run(['node','--check',str(H/'playback.cjs')],check=True);checks+=1
if len(sys.argv)>1:
 work=P(sys.argv[1]);stages=P(sys.argv[2]) if len(sys.argv)>2 else None
 for n,m,rs in zip((1,2,8),(m1,m2,m8),(x['restore1'],x['restore2'],x['restore8'])):
  site=work/f'site{n}';restored=work/f'restored{n}';z=work/f'control{n}'/'lm09-archive.zip';actual=A.read_marker(site/A.MARK)
  check(actual==m and A.digest(z)==m['archiveSha256'] and A.digest(work/f'restored{n}.zip')==m['archiveSha256'],'actual local remote ZIP')
  inv=A.inventory(site);check(inv==A.inventory(restored),'actual full restoration byte inventory');del inv[A.MARK]
  check(A.parse(z,m)['inventory']==inv and A.verified(restored)==m['detail'] and A.sha(A.pack(inv))==rs['inventorySha256'],'actual archive and reconstructed site')
 check(A.digest(work/'pages.tar')==x['pagesArtifact']['tarSha256'],'actual Pages tar digest')
 r0=work/'restored2'/A.V;r1=work/'restored8'/A.V;assert A.R.inv(r0/'releases'/m2['detail']['active'])==A.R.inv(r1/'releases'/m2['detail']['active']);checks+=1
 if stages:
  old=A.R.rows_of(r1,A.R.pointer(r1)['active']);new=A.R.rows_of(stages/'gen8',A.R.pointer(stages/'gen8')['active']);check(old==new,'actual direct catch-up vs sequential')
print(json.dumps({'status':'PASS','checks':checks,'hostedFaultChecks':len(x['checks']),'browserChecks':b['checks']+e['checks'],'actualArchiveOptional':len(sys.argv)>1,'liveChanged':False,'IXChanged':False}))
