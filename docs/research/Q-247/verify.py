#!/usr/bin/env python3
"""Independent route proof verification and optional actual full-site/projection inventories."""
import ast,gzip,json,sys,subprocess
from pathlib import Path as P
import project as Q
A=Q.A;H=Q.H;checks=0
def check(v,m):
 global checks
 assert v,m;checks+=1
def g(n):return json.loads(gzip.decompress((H/n).read_bytes()))
x=g('route-evidence.json.gz');m=g('map-evidence.json.gz');b=g('browser-evidence.json.gz');z=json.loads((H/'migration-browser.json').read_text());q=x['graph'];pr=q['projection'];pc=x['conservative'];pm=m['projection'];strict=x['strict'];head=x['source']['commit']
check(x['status']==m['status']==b['status']==z['status']=='PASS','proof status')
check(head=='5279c474136ac9c83d8a57ffd8d2e63f78895c89' and x['source']['files']==5963 and x['source']['bytes']==484604577,'actual public Git source')
check(strict['fullBytes']==strict['projectedBytes']==517709328 and strict['fullFiles']==strict['projectedFiles']==6250 and strict['removedRoutes']==0 and strict['strictRoutePreserving'],'strict byte path preservation gives no reduction')
check(x['full']['digest']==strict['projectedInventorySha256']==x['recovery']['sha256']==m['recovery']['sha256'],'full exact recovery')
check(x['protected']==2902 and q['groups']['docs']=={'files':5709,'bytes':454366661} and q['groups']['npz']=={'files':1660,'bytes':347641301},'actual research/NPZ stock')
check(q['duplicateContentGroups']==233 and q['duplicateBytesHypothetical']==45619807,'hypothetical duplicate content only')
check(len(q['htmlEntrypoints'])==10 and set(q['researchAppDirectories'])==Q.APP_ROOTS,'actual all public HTML entries & app directories')
check(len(q['browserEdges'])==450 and len(q['markdownEdges'])==1092 and len(q['knownMissingOrUnresolved'])==309 and q['repoLinks']==31,'static graph references')
check(not(q['explicitLinkedOmitted'] or q['browserReferencedOmitted'] or q['namedMarkdownOmitted'] or q['mapDataOmitted']),'no known explicit/browser/map/named docs path omitted')
check(len(q['scriptReferencedOmitted'])==234,'aggressive excludes named offline script files; conservative keeps them')
check(q['groups']['mapsOrDataProtectedNPZ']['files']==7 and m['groups']['geometryHeaderProtectedNPZ']=={'files':457,'bytes':94296748},'map-sensitive NPZ keys')
for p,files,removed,n in ((pr,4701,1551,185261044),(pc,4935,1317,231186441),(pm,5295,958,297998830)):
 check(p['sourceCommit']==head and not p['strictRoutePreserving'] and p['projectedFiles']==files and p['removedRoutes']==removed and p['projectedBytes']==n,'actual projection cost')
 check(p['fullBytes']-p['removedBytes']+sum(v['bytes'] for v in p['generated'].values())==p['projectedBytes'] and p['fullFiles']-p['removedRoutes']+len(p['generated'])==p['projectedFiles'],'independent byte/route arithmetic')
 check(len(p['removedInventory'])==removed and all(n.startswith(Q.RESEARCH) and n.endswith('.npz') and len(v['gitBlob'])==40 and len(v['sha256'])==64 for n,v in p['removedInventory'].items()),'only exact Git NPZ omitted')
check(set(pm['removedInventory'])<set(pc['removedInventory'])<set(pr['removedInventory']),'strictly nested opt-in variants')
check(not(set(pm['removedInventory'])&set(m['geometryHeaderProtected'])) and m['oldCandidateSubset'] and m['oldConservativeSubset'],'map-conscious exact superset')
check(x['recovery']['restoredGitLeaves']==1551 and m['recovery']['restoredGitLeaves']==958 and x['recovery']['files']==m['recovery']['files']==6250 and x['recovery']['bytes']==m['recovery']['bytes']==517709328,'exact Git+projected recovery')
check('acknowledgement' in x['unapprovedRejected'] and not x['liveChanged'] and not x['IXChanged'],'explicit route change required')
log=json.loads((H/'browser-log.txt').read_text().splitlines()[-1]);check(b['checks']==log['checks']==223 and log['requests']==535 and b['browser']=='151.0.7922.34' and b['external']==[],'actual browser parity')
old=b['runs']['full'];new=b['runs']['candidate'];check(set(old)==set(new)=={'legacy','preview','Q64','Q205','Q197chrome','Q197node','Q142','Q148','Q184'},'all actual entrypoints')
for n in old:
 a=old[n];c=new[n];check(a['net']['missing']==c['net']['missing'],'baseline missing paths preserved '+n)
 if n in ('legacy','preview'):
  for field in (('live','genesis','compare') if n=='legacy' else ('current','compare','pin')):check(a[field]==c[field],'exact UI/compare '+n)
 else:check(a['proof']==c['proof'] and a['net']['paths']==c['net']['paths'],'actual standalone result '+n)
check(old['Q64']['proof']['state']=='error' and old['Q64']['net']['missing']==['docs/research/Q-64/data/valles.bin'] and old['Q205']['proof']['iframes']==0 and old['Q205']['net']['missing']==['docs/research/Q-205/policy.json'],'known pre-existing missing inputs, not new bugs')
check(len(old['Q142']['proof']['cases'])==16 and len(old['Q142']['proof']['guards'])==9 and old['Q148']['proof']['complete'] and len(old['Q148']['proof']['stages'])==6 and old['Q184']['proof']['complete'] and len(old['Q184']['proof']['stages'])==4,'working old research apps')
o=b['oldPaths'];check(o['baseline']['status']==200 and o['baseline']['sha']==o['omittedPath']['sha256'] and o['candidate']['status']==o['conservative']['status']==404 and o['keptScript']['path'] not in pc['removedInventory'],'direct old raw route changes explicit')
for t in o['kept']:check(t['status']==200 and t['path'] not in pr['removedInventory'],'kept actual raw route')
check(z['checks']==539 and z['paths']==176 and z['external']==[] and z['actualNavigationStatus']==z['missing']['status']==404 and z['baseline']['status']==200 and z['missing']['sha']!=z['baseline']['sha'] and z['missing']['type']=='text/html','custom 404 not transparent')
check(z['oldPath'] in pm['removedInventory'] and z['pinnedLink'].startswith('https://raw.githubusercontent.com/reiinf/living-mars/'+head+'/'),'pinned guidance only')
for f in H.glob('*.py'):ast.parse(f.read_text());checks+=1
for f in H.glob('*.sh'):subprocess.run(['bash','-n',str(f)],check=True);checks+=1
for f in H.glob('*.cjs'):subprocess.run(['node','--check',str(f)],check=True);checks+=1
if len(sys.argv)>1:
 work=P(sys.argv[1]);root=P(sys.argv[2]) if len(sys.argv)>2 else H.parents[2]
 full=A.inventory(work/'full');check(A.sha(A.pack(full))==strict['sourceInventorySha256'],'actual complete full site')
 for name,p in (('candidate',pr),('conservative',pc),('map-conscious',pm)):
  actual=A.inventory(work/name);removed=p['removedInventory'];expect={n:v for n,v in full.items() if n not in removed}
  check(actual=={**expect,**p['generated']} and A.sha(A.pack(actual))==p['projectedInventorySha256'],'actual every retained/removed byte '+name)
  idx=json.loads((work/name/Q.ARCHIVE/'index.json').read_bytes());check(idx['sourceCommit']==head and len(idx['entries'])==len(removed),'actual archive index')
  git=Q.git_leaves(root,head)
  for t in idx['entries']:
   n=t['path'];v=removed[n];check(n in git and git[n]==t['gitBlob']==v['gitBlob'] and t['sha256']==full[n]['sha256']==v['sha256'] and t['bytes']==v['bytes'] and n not in actual,'exact pinned archive mapping')
  # all actual browser routes must still exist (negative baseline routes excluded)
  for v in old.values():
   for n in v['net']['paths']:check(n in actual and actual[n]==full[n],'actual runtime route '+n)
 for name in ('recovered','map-recovered'):check(A.inventory(work/name)==full,'actual reconstructed full site '+name)
 inv,gg=Q.scan(work/'full');check(inv==full and gg['omitted']==q['omitted'] and gg['conservativeOmitted']==q['conservativeOmitted'] and gg['mapConservativeOmitted']==sorted(pm['removedInventory']) and gg['geometryHeaderProtected']==m['geometryHeaderProtected'],'independent actual route/geometry recompute')
print(json.dumps({'status':'PASS','checks':checks,'browserChecks':b['checks']+z['checks'],'actualOptional':len(sys.argv)>1,'strictRouteSavings':0,'liveChanged':False,'IXChanged':False}))
