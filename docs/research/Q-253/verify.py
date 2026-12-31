#!/usr/bin/env python3
"""Independent static evidence and optional actual stage/pack verification."""
from pathlib import Path as P
import argparse,gzip,json,sys
import project as T
A=T.A;R=T.R
sys.path.insert(0,str(T.H.parent/'Q-241'))
import catalog as C
H=T.H;HEAD='d4bac031da93b8a634d683678370a0eb8434a6aa'
n=0
def must(x,m):
 global n;n+=1
 if not x:raise AssertionError(m)
def gz(p):return json.loads(gzip.decompress(p.read_bytes()))
def main(work=None,stages=None,proof=None,browser=None):
 ev=gz(proof or H/'proof.json.gz');br=gz(browser or H/'browser.json.gz')
 must(ev['status']=='PASS' and ev['source']==HEAD and ev['IXChanged'] is False and ev['publicRoutesChanged'] is False,'source and no mutation')
 must(len(ev['runs'])==4 and len(ev['guards'])==4,'four real archive runs/guards')
 old=None
 for x in ev['runs']:
  p=x['projection'];m=x['archiveMarker'];C.validate_marker(m);must(m['sourceCommit']==HEAD and p['sourceCommit']==HEAD,'source pin')
  must(p['mount']==T.MOUNT and p['siteFiles']==p['baseFiles']+p['files'] and p['siteBytes']==p['baseBytes']+p['bytes'],'additive inventory')
  must(p['bytes']<T.CAP and p['files']<T.FILE_CAP and p['assetFiles']==87 and p['canonicalPreviewBytes']-p['bytes']>27_000_000,'budget and no asset duplication')
  must(p['assetBundle']==ev['runs'][0]['projection']['assetBundle'],'root asset lease')
  must(x['canonicalBytes']==p['baseBytes']+p['canonicalPreviewBytes'],'exact canonical size')
  must(x['archiveRestore']['siteBytes']==x['canonicalBytes']+len(A.pack(m)),'restored canonical complete')
  must(p['editions'][0]['canonicalEdition']==m['detail']['active'] and p['editions'][0]['manifest'] and p['editions'][0]['source']==HEAD,'canonical edition pin')
  for e in p['editions']:
   must(e['rowCounts'][0]==e['rowCounts'][2] and e['rowCounts'][0]>=792 and len(e['rowsSha256'])==64,'actual frames/rollups')
   must(len(e['changedFiles'])>=2 and 'src/resource-cache.mjs' in e['changedFiles'],'asset URL seam')
   must(all(i.endswith(('.mjs','.js','.css','.html')) for i in e['changedFiles']),'no data changed')
  if old:
   must(m['predecessor']==A.sha(A.pack(old['archiveMarker'])),'Q241 catalog predecessor')
   must(p['editions'][1]==old['projection']['editions'][0],'prior thin/canonical exact descriptor and rows')
  old=x
 must(br['status']=='PASS' and br['external']==[] and br['browser']=='151.0.7922.34','locked actual browser')
 must([x['width'] for x in br['cases']]==[390,320,1440],'actual device widths')
 for x in br['cases']:
  must(x['canonical']==x['exact'] and x['exact']['fine']>=.999,'exact settled high zoom pixels')
  must(x['worker']['painted']>0 and x['workerPath'].endswith('/preview-raster.js'),'retired lazy worker')
  must(x['resources']['assetCatalog']['checks']>0 and x['resources']['assetCatalog']['loads']==1,'pinned map resource')
  must(x['future']==x['expiredLast'] and x['current']>x['opening']['utc'],'future/expired/current archive')
  must(x['pre']['journal']>0 and x['pre']['compare']['frames'] and len(x['swaps'])==3,'journal/compare and three swaps')
  must(x['assetRequests']>0,'actual root map requests')
  for s,r in zip(x['swaps'],ev['runs'][1:]):must(s['id']==r['projection']['editions'][0]['edition'],'browser actual thin ID')
 reqs=br['requestLog'];must(len(reqs)==br['requests'] and sum(x.get('bytes',0) for x in reqs)==br['bytes'],'request accounting')
 thin=[r for r in reqs if r['mode']=='thin'];must(thin and all(x['status']==200 for x in thin),'thin request success')
 from re import search
 must(not any('shared-assets/' in x['n'] or search(r'(?:^|/)(?:checkpoints|world\.js|checkpoint-cache\.js|water-replay\.js|hydrology\.js|simulation\.js)(?:/|$)',x['n']) for x in thin),'no solver, seed or duplicated map URI')
 must(all(x['n'].startswith((T.MOUNT,'assets/')) for x in thin),'exact static path namespaces')
 for x in br['legacy']['sample']:must(x['status']==200 and len(x['sha'])==64,'old public route')
 must(int(br['legacy']['oldResearch']['next'])>int(br['legacy']['oldResearch']['first']),'old Q197 playable')
 if work:
  for x,name in zip(ev['runs'],('gen1','worker-plain','gen3','gen4')):
   g=x['generation'];p=x['projection'];base=work/f'base{g}';thin=work/f'thin{g}';canonical=stages/name
   inv=A.inventory(thin);orig=A.inventory(base)
   must({k:v for k,v in inv.items() if not k.startswith(T.MOUNT)}==orig,'every original root leaf preserved')
   must(A.sha(A.pack(orig))==p['baseSha256'] and A.sha(A.pack(inv))==p['siteSha256'],'actual full inventory hashes')
   v=T.thin_validate(thin,canonical,HEAD)
   for k,v0 in v.items():must(v0==p[k],'independent thin '+k)
   catdir=work/f'catalog{g}';m=C.read_marker(catdir/'marker.json');must(m==x['archiveMarker'],'archive marker')
   c=C.parse(catdir/'catalog.json.gz',m)
   expected={**orig,**{A.V+k:v for k,v in R.inv(canonical).items()}}
   must(c['inventory']==expected,'catalog full original root + exact canonical')
   seen=set()
   for pk,d in c['packs'].items():
    wanted={k for k,v in c['objects'].items() if v['pack']==pk}
    for key,b in C.pack_objects(work/'packs'/(pk+'.zip'),pk,d,wanted):
     must(key not in seen and len(b)==c['objects'][key]['bytes'] and A.sha(b)==key,'actual immutable packed object')
     seen.add(key)
   must(seen==set(c['objects']),'all referenced packed bytes')
   for k,w in inv.items():
    must(A.pathok(k) and w['bytes']>=0,'actual leaf safety')
  # all actual successful thin requests are present in at least one actual stage with exact SHA.
  allinv=[A.inventory(work/f'thin{i}') for i in range(1,5)]
  for r in [r for r in reqs if r['mode']=='thin']:
   must(any(i.get(r['n'])=={'bytes':r['bytes'],'sha256':r['sha256']} for i in allinv),'actual HTTP response exact leaf')
 print(json.dumps({'status':'PASS','checks':n,'actual':bool(work),'browserChecks':br['checks'],'runs':4}))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('work',nargs='?',type=P);p.add_argument('stages',nargs='?',type=P);p.add_argument('--proof',type=P);p.add_argument('--browser',type=P);a=p.parse_args();main(a.work,a.stages,a.proof,a.browser)
