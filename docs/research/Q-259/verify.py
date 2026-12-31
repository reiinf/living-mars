#!/usr/bin/env python3
"""Independent packaged demo integrity and optional actual hosted-root verification."""
import argparse,gzip,json,hashlib,subprocess,re
from pathlib import Path as P
import project as Q
H=Q.H;A=Q.A;R=Q.R;checks=0
def must(x,m):
 global checks;checks+=1
 if not x:raise AssertionError(m)
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
def main(root,demo,evidence,browser,site=None,canonical=None):
 e=gz(evidence);p=e['demo'];b=gz(browser);d=p['descriptor'];inv=p['inventory']
 must(e['liveChanged'] is False and e['IXChanged'] is False and p['source']==Q.HEAD,'source and no mutation')
 must(p['status']=='PASS' and Q.validate(demo,root,canonical)==(p if canonical else p|{'changedPresentation':None}),'actual demo independently rechecked')
 must(p['counts']==[719,203,719] and p['bytes']<Q.CAP and p['largest']<Q.LEAF_CAP and p['files']==113,'exact archive and budget')
 must(d['coverage']['endUtcMs']==1798799820000 and d['generatedUtc']=='2026-12-31T15:40:00.000Z','finite dates')
 must(d['thinProjection']['canonicalEdition']==e['canonicalEdition']==Q.sha(Q.pack(e['canonicalDescriptor'])),'canonical descriptor digest')
 must(all(d[k]==e['canonicalDescriptor'][k] for k in ('identity','coverage','manifestSha256','sharedAssets','sharedChunks','sourceCommit','generatedUtc')),'canonical physics identity')
 must(e['producer']['stats']['publishedSeedStatus']=='compatible' and e['producer']['stats']['reused']==719 and e['producer']['stats']['sampled']==0,'actual compatible historical computation')
 must(e['producer']['manifestSha256']==d['manifestSha256'] and e['producer']['rollups']['manifestSha256']==d['files']['data/snapshots/rollups/manifest.json']['sha256'],'producer exact manifests')
 must(e['producer']['rollups']['frames']==719 and e['producer']['rollups']['checks']==118072,'actual rollup checks')
 must(e['prior']['exactCommonFramesAndRollups']==719 and e['prior']['preservedDaily']==202,'old source overlap')
 for n,h in d['researchSourceSha256'].items():
  path=(H/n.split('/')[-1]) if n.startswith('Q-259/') else root/'docs/research'/n
  must(path.is_file() and Q.sha(path.read_bytes())==h,'source hash '+n)
  if not n.startswith('Q-259/'):
   blob=subprocess.check_output(['git','-C',str(root),'show',Q.HEAD+':docs/research/'+n]);must(Q.sha(blob)==h,'exact published source pin '+n)
 for n,h in e['rootTrees'].items():must(subprocess.check_output(['git','-C',str(root),'rev-parse',Q.HEAD+':'+n],text=True).strip()==h,'Git tree pin '+n)
 for n,v in inv.items():must(v==A.record(demo/n),'actual demo leaf '+n)
 a=d['sharedAssets']['files'];must(len(a)==87 and Q.sha(Q.pack(a))==d['thinProjection']['rootBundle'],'root assets catalog')
 for n,v in a.items():must(v==A.record(root/'assets'/n),'actual root asset '+n)
 pth=demo/'releases'/p['edition'];allow=json.loads((pth/'module-allowlist.json').read_bytes());must(set(allow)=={n.name for n in (pth/'src').iterdir() if n.is_file()},'allowlist bijection')
 must(not any(n in allow for n in ('world.js','checkpoint-cache.js','water-replay.js','hydrology.js','simulation.js')),'no physical solver')
 must(b['status']=='PASS' and b['browser']=='151.0.7922.34' and b['external']==[],'actual locked browser')
 must([x['width'] for x in b['cases']]==[390,320,1440],'actual device contexts')
 for x in b['cases']:
  must(x['canonical']==x['exact'] and x['exact']['fine']>=.999,'exact RGBA settled vs Q252 safe')
  must(x['opening']['framePins']['manifest']==d['manifestSha256'] and x['opening']['rollup']=='ready','actual opening data pin')
  must(x['future']==x['expiredLast']==d['coverage']['endUtcMs'] and 'покрытие закончилось' in x['expired'],'explicit expiry')
  must(x['pre']['journal']>0 and x['pre']['compare']['frames'],'journal and A/B')
  must(x['worker']['painted']>0 and x['worker']['finalSubmitted']>0,'actual worker and final attempt')
  must(x['resources']['assetCatalog']['checks']>=4 and x['resources']['assetCatalog']['loads']==1,'direct asset pin')
 must(b['fault']['faulted']>=2 and b['fault']['retryReady'] and b['fault']['iceRetry'] and 'Нет проверенной редакции' in b['fault']['message'],'same-size map tamper guards')
 must(int(b['legacy']['oldResearch']['next'])>int(b['legacy']['oldResearch']['first']),'old Q197 route')
 reqs=b['requestLog'];must(len(reqs)==b['requests'] and sum(x.get('bytes',0) for x in reqs)==b['bytes'],'network accounting')
 net=[x for x in reqs if x['mode']=='demo']
 must(all(x['status']==200 and not x['fault'] and not re.search(r'(?:^|/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js|simulation\.js)(?:/|$)',x['n']) and 'shared-assets/' not in x['n'] for x in net),'normal demo no physical solver or duplicate map')
 for x in net:
  path=x['n'];v={'bytes':x['bytes'],'sha256':x['sha256']}
  if path.startswith(Q.MOUNT):must(inv[path.removeprefix(Q.MOUNT)]==v,'actual HTTP demo bytes')
  elif path.startswith('assets/'):must(a[path.removeprefix('assets/')]==v,'actual HTTP shared asset bytes')
  else:raise AssertionError('outside actual demo/asset root '+path)
 if site:
  allinv=A.inventory(site);orig={n:v for n,v in allinv.items() if not n.startswith(Q.MOUNT)};old=e['root']
  must(len(orig)==old['existingPaths'] and Q.sha(Q.pack(orig))==old['existingSha256'],'actual unchanged root paths')
  must(Q.sha(Q.pack(allinv))==old['siteSha256'] and len(allinv)==old['sitePaths'],'actual local static root inventory')
  gitblobs={}
  for raw in subprocess.check_output(['git','-C',str(root),'ls-tree','-r','-z',Q.HEAD]).split(b'\0'):
   if not raw:continue
   meta,n=raw.decode().split('\t');mode,typ,h=meta.split(' ')
   if n.split('/')[0] not in A.ROOTS or n.startswith(A.Q):continue
   gitblobs[n]=h
   payload=(site/n).read_bytes();must(hashlib.sha1(b'blob '+str(len(payload)).encode()+b'\0'+payload).hexdigest()==h,'untouched Git route '+n)
  must(len(gitblobs)==old['trackedLeaves'] and Q.sha(Q.pack(gitblobs))==old['sourceGitBlobMapSha256'],'exact source leaves')
  must(A.checked_index(site)==old['q21'],'unchanged old Q21 package')
 print(json.dumps({'status':'PASS','checks':checks,'actualRoot':bool(site),'browserChecks':b['checks'],'demoBytes':p['bytes'],'demoFiles':p['files']}))
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--root',type=P,default=H.parents[2]);p.add_argument('--demo',type=P,default=H/'demo');p.add_argument('--evidence',type=P,default=H/'evidence.json.gz');p.add_argument('--browser',type=P,default=H/'browser.json.gz');p.add_argument('--site',type=P);p.add_argument('--canonical',type=P);a=p.parse_args();main(a.root,a.demo,a.evidence,a.browser,a.site,a.canonical)
