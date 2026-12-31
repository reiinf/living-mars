#!/usr/bin/env python3
"""Actual eight Q234 editions, real source Git leases, local HTTP durable pack remote."""
import argparse,copy,hashlib,importlib.util,json,os,shutil,subprocess,sys,time,urllib.request
from pathlib import Path as P
import catalog as C,transport as T
A=C.A;R=C.R;H=C.H;ROOT=H.parents[2]
# Existing test HTTP server handles actual files and mock fast-forward Git API.
sys.path.insert(0,str(H.parent/'Q-229'))
spec=importlib.util.spec_from_file_location('q229harness',H.parent/'Q-229/harness.py');M=importlib.util.module_from_spec(spec);spec.loader.exec_module(M);BaseRemote=M.Remote
class Remote(BaseRemote):
 def __init__(self,assets):
  super().__init__();self.assetdir=assets;assets.mkdir();self.assetnames={};self.calls=[]
 def api(self,e,method='GET',body=None):
  if e.startswith('releases/tags/'):
   t=e.split('/')[-1];h=t.split('-')[-1];f=self.assets[h];return {'tag_name':t,'draft':False,'assets':[{'name':self.assetnames[h],'state':'uploaded','size':f.stat().st_size,'digest':'sha256:'+h}]}
  return super().api(e,method,body)
 def command(self,args,*a,**k):
  req=args[0]=='gh' and args[1]=='release';assert req,args;self.calls.append(args[2])
  if args[2]=='create':
   tag=args[3];h=tag.split('-')[-1];p=P(args[4]);target=args[args.index('--target')+1]
   assert tag not in self.tags and h not in self.assets and A.digest(p)==h
   dest=self.assetdir/(h+('.zip' if p.name.endswith('.zip') else '.gz'));shutil.copyfile(p,dest)
   self.assets[h]=dest;self.assetnames[h]=p.name;self.tags[tag]=target
  elif args[2]=='download':
   tag=args[3];h=tag.split('-')[-1];p=P(args[args.index('--output')+1])
   with urllib.request.urlopen(self.url+'archive/'+h,timeout=40) as res,p.open('xb') as f:shutil.copyfileobj(res,f)
  else:raise AssertionError(args)
  return subprocess.CompletedProcess(args,0)
def git(*a):return subprocess.check_output(['git','-C',str(ROOT),*a],text=True).strip()
def rebind_cold(store,oldhead):
 ptr=R.pointer(store);ids={}
 for i in ptr['retained']:
  d=R.read_edition(store,i)
  if d['generatedUtc'].startswith('2026-12-31'):
   t=store/'releases'/i;d['sourceCommit']=oldhead;b=C.pack(d);new=C.sha(b);(t/'release.json').write_bytes(b);t.rename(t.with_name(new));ids[i]=new
  else:ids[i]=i
 nn=[ids[i] for i in ptr['retained']];(store/'active.json').write_bytes(C.pack({'schema':ptr['schema'],'active':nn[0],'previous':nn[1] if len(nn)>1 else None,'retained':nn}));R.validate_store(store)
 return nn
def rowproof(store):
 id_=R.pointer(store)['active'];r,a,v=R.rows_of(store,id_)
 return {'frames':len(r),'archiveRows':len(a),'rollups':len(v),'rowDigest':C.sha(C.pack([[k,r[k],v[k]] for k in sorted(r)])),'manifest':R.read_edition(store,id_)['manifestSha256'],'active':id_}
def main(work,stages,cp):
 work.mkdir(exist_ok=True);start=time.monotonic();checks=[];runs=[]
 def ok(name,fn):
  v=fn();checks.append({'check':name,'result':'PASS'});return v
 def no(name,fn):
  try:fn()
  except Exception as e:checks.append({'check':name,'result':'REJECTED','reason':str(e)[:250]});return
  raise AssertionError('NOT rejected '+name)
 new=git('rev-parse','HEAD');old=git('rev-parse','HEAD^')
 assert new=='0b6addaff7ee6eacc0c69151ceb3926c8a12798d' and old=='0f0a57469a64b04642d0855d561532c38d363828'
 paths=git('diff','--name-only',old,new).splitlines()
 assert paths and all(x.startswith('docs/research/') or x=='BACKLOG.md' for x in paths)
 # Real same Q234 sources on both commits; old descriptor source is actual old root.
 for rel in ('src','assets','data','scripts','docs/research/Q-210','docs/research/Q-228','docs/research/Q-234'):
  assert git('rev-parse',old+':'+rel)==git('rev-parse',new+':'+rel),rel
 proof={'source':{'old':old,'new':new,'oldTree':git('rev-parse',old+'^{tree}'),'newTree':git('rev-parse',new+'^{tree}'),'srcTree':git('rev-parse',new+':src'),'changedPaths':paths}}
 b1=work/'old-base';b2=work/'new-base';A.gitbase(ROOT,old,b1);A.gitbase(ROOT,new,b2)
 i1=A.inventory(b1);i2=A.inventory(b2);proof['roots']=[{'source':h,'files':len(i),'bytes':sum(v['bytes'] for v in i.values()),'digest':C.sha(C.pack(i))} for h,i in ((old,i1),(new,i2))]
 r=Remote(work/'remote-assets');g=T.GitHub(r.api,r.command,r.get);r.main=old
 legacy=work/'legacy';shutil.copytree(H.parent/'Q-210/public-checkpoint',legacy/A.Q);r.site=legacy
 prev=None;prevdir=None;prevfull=None;confirmed=None;prevsite=None;prevrest=None;oldpins={}
 def restore_from(m,base,name):
  cpath=work/(name+'.catalog.gz');g.download_catalog(m,cpath);dst=work/name;rep=C.restore(cpath,m,base,dst,g.get_pack);return dst,rep
 for n in range(1,9):
  stage=stages/('candidate' if n==2 else 'gen'+str(n))
  for _ in range(150):
   if (stage/'active.json').exists() and (stages/(['cold','warm'][n-1] if n<=2 else 'day'+str(n))).with_suffix('.json').exists():break
   time.sleep(2)
  assert stage.exists(),stage
  base=b1 if n==1 else b2;source=old if n==1 else new;r.main=source
  site=work/f'site{n}';shutil.copytree(base,site);shutil.copytree(cp/f'cp{n}',site/A.Q);(site/A.V).parent.mkdir();shutil.copytree(stage,site/A.V)
  ids=rebind_cold(site/A.V,old);p=R.pointer(site/A.V)
  srcrows=R.rows_of(stage,R.pointer(stage)['active']);r0=R.rows_of(site/A.V,p['active']);assert r0==srcrows
  if n==1:oldpins=R.read_edition(site/A.V,p['active'])
  elif n in (2,3):assert oldpins==R.read_edition(site/A.V,ids[-1])
  if prevsite:
   overlap=R.overlap(site/A.V,p['previous'],p['active']);assert overlap['preservedDaily']>0
   prevstore=prevsite/A.V;assert R.inv(prevstore/'releases'/p['previous'])==R.inv(site/A.V/'releases'/p['previous'])
  else:overlap=None
  fullzip=work/f'full{n}.zip';full=A.seal(site,source,C.sha(C.pack(prevfull)) if prevfull else None,fullzip);prevfull=full
  cdir=work/f'catalog{n}';m,stats=C.seal(site,source,prev,prevdir/'catalog.json.gz' if prevdir else None,cdir)
  (site/A.MARK).write_bytes(C.pack(m));cat=C.parse(cdir/'catalog.json.gz',m)
  now=A.ms(m['detail']['generatedUtc'])+60000
  expected,oldledger=g.ledger();assert expected==confirmed
  if n==2:no('stale real main Git lease after source change',lambda:g.preflight(expected,prev,m,'advance',old,now))
  ok('preflight real source and current public lease day'+str(n),lambda:g.preflight(expected,prev,m,'advance',source,now,bootstrap=prev is None))
  ok('all pack readbacks before catalog publication day'+str(n),lambda:g.publish(cdir))
  # No publication was confirmed by uploading immutable assets.
  if n==2:
   no('failed deployment keeps previous confirmed catalog',lambda:g.confirm(expected,oldledger,m,'advance',source));assert g.ledger()[0]==confirmed and g.live()==prev
   r.fault='corrupt-asset';no('same-length catalog corruption rejected',lambda:g.download_catalog(m,work/'corrupt-catalog.gz'))
   packid,desc=next(iter(cat['packs'].items()));no('same-length pack corruption rejected',lambda:g.get_pack(packid,desc,work/'corrupt-pack.zip'));r.fault=None
   wrong=copy.deepcopy(m);wrong['sourceCommit']=old;wrong['detail']['editionSource']=old
   no('catalog source tag mismatch rejected',lambda:g.download_catalog(wrong,work/'wrong-source-catalog.gz'))
  r.site=site
  if n==2:no('new public marker vs stale ledger rejects second run',lambda:g.preflight(expected,prev,m,'advance',source,now,bootstrap=prev is None))
  confirmed=ok('confirmation CAS after exact visible bytes day'+str(n),lambda:g.confirm(expected,oldledger,m,'advance',source))
  # All temporary workflow artifacts expired; durable packs and catalogs alone needed.
  r.artifacts['run'+str(n)]=fullzip;r.expire();assert not r.artifacts
  restored,report=ok('complete independent HTTP pack recovery day'+str(n),lambda:restore_from(m,base,'restored'+str(n)))
  assert A.inventory(site)==A.inventory(restored) and R.rows_of(restored/A.V,p['active'])==r0
  if n==2:
   no('old source cannot recover new catalog',lambda:C.restore(work/'restored2.catalog.gz',m,b1,work/'wrong-base',g.get_pack))
   no('stale CAS cannot overwrite confirmed day2',lambda:g.cas(expected,oldledger,m))
   # Rollback across actual Git source change; old source recovered separately.
   h2,ld2=g.ledger();assert ld2['previous']==prev
   rb=ok('explicit old-source rollback guard',lambda:g.preflight(h2,m,prev,'rollback',source,now))
   r.site=prevsite;hr=ok('rollback exact confirmed older source',lambda:g.confirm(h2,ld2,prev,'rollback',source))
   assert g.ledger()[1]['current']==prev
   # Return forward to already validated catalog; no duplicate uploads.
   _,ldr=g.ledger();r.site=prevsite;g.preflight(hr,prev,m,'advance',source,now);r.site=site
   confirmed=ok('re-advance exact existing durable catalog after rollback',lambda:g.confirm(hr,ldr,m,'advance',source))
  runs.append({'generation':n,'marker':m,'catalog':stats,'baselineFullZipBytes':fullzip.stat().st_size,'restored':report,'records':rowproof(restored/A.V),'overlap':overlap,'retained':p['retained'],'packDescriptors':cat['packs'],'newRemoteAssetCount':len(r.assets)})
  print('generation',n,'new bytes',stats['newPackBytes']+stats['catalogBytes'],'packs',stats['lanes'],'compacted',stats['compacted'],flush=True)
  fullzip.unlink() # only local comparison ZIP, not the durable remote
  # Keep day1 and final two full sites for old-source and immediate rollback tests.
  if prevsite and n>2 and n!=8 and prevsite.name!='site1':
   shutil.rmtree(prevsite);shutil.rmtree(prevrest)
  prev=m;prevdir=cdir;prevsite=site;prevrest=restored
 # Recovery from latest catalog must not need any earlier catalog. Hide only their metadata.
 last=runs[-1];lastm=last['marker'];hidden={h:p for h,p in r.assets.items() if h!=lastm['catalogSha256'] and r.assetnames[h]=='lm09-catalog.json.gz'}
 for h in hidden:r.assets.pop(h)
 fresh,ind=ok('latest catalog independently restores without earlier catalog chain',lambda:restore_from(lastm,b2,'latest-independent'))
 assert A.inventory(fresh)==A.inventory(prevsite)
 r.assets.update(hidden)
 # Missing referenced pack fails before successful restore; do not delete any real/scratch remote file.
 h,d=next(iter(last['packDescriptors'].items()));saved=r.assets.pop(h)
 no('missing referenced pack blocks restoration',lambda:C.restore(work/'restored8.catalog.gz',lastm,b2,work/'missing-pack-site',g.get_pack))
 assert not (work/'missing-pack-site').exists();r.assets[h]=saved
 # Latest compaction never removes old reachable backups. Recover original old Git source after all 8 runs.
 oldm=runs[0]['marker'];anc,ancproof=ok('old catalog exact recovery after all compactions',lambda:restore_from(oldm,b1,'old-after-compaction'))
 assert A.inventory(anc)==A.inventory(work/'site1') and R.read_edition(anc/A.V,oldm['detail']['active'])==oldpins
 # Detect old pointer rollback versus latest; automatic advance cannot regress.
 no('normal advance cannot rollback to old catalog',lambda:g.preflight(confirmed,lastm,oldm,'advance',new,A.ms(lastm['detail']['generatedUtc'])+60000))
 # Actual compact recovery stats, including catalog bytes and unique pack objects physically present remotely.
 totalFull=sum(v['baselineFullZipBytes'] for v in runs);totalPacked=sum(p.stat().st_size for p in r.assets.values())
 computed=sum(v['catalog']['newPackBytes']+v['catalog']['catalogBytes'] for v in runs);assert totalPacked==computed
 assert any('dynamic' in v['catalog']['compacted'] for v in runs)
 assets={h for v in runs for h,d in v['packDescriptors'].items() if d['lane']=='assets'};assert len(assets)==1
 proof.update({'status':'PASS','runs':runs,'checks':checks,'transport':{'actualLocalHTTPRequests':r.requests,'actualLocalHTTPBytes':r.bytes,'ghCreateCalls':r.calls.count('create'),'ghDownloadCalls':r.calls.count('download'),'durableAssets':len(r.assets),'catalogs':len([h for h in r.assets if r.assetnames[h]=='lm09-catalog.json.gz']),'realGitHubWrites':0,'remoteDeletion':0},'independentLatest':ind,'oldAfterCompaction':ancproof,'storage':{'fullZIPBytes8':totalFull,'packCatalogBytes8':totalPacked,'savingsFraction':1-totalPacked/totalFull,'assetsPackBytes':next(d['bytes'] for v in runs for h,d in v['packDescriptors'].items() if h in assets),'warmAverageBytes':sum(v['catalog']['newPackBytes']+v['catalog']['catalogBytes'] for v in runs[1:])/7,'fixedWarm365Bytes':(totalPacked-runs[0]['catalog']['newPackBytes']-runs[0]['catalog']['catalogBytes'])/7*365+runs[0]['catalog']['newPackBytes']+runs[0]['catalog']['catalogBytes'],'maxRecoveryPacks':max(v['catalog']['referencedPacks'] for v in runs),'maxRecoveryBytes':max(v['catalog']['referencedBytes']+v['catalog']['catalogBytes'] for v in runs),'maxSiteBytes':max(v['catalog']['siteBytes'] for v in runs),'caps':C.LANES},'elapsedSeconds':time.monotonic()-start})
 (work/'evidence.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps({'checks':len(checks),'storage':proof['storage']}))
 r.server.shutdown()
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('work','stages','cp'):p.add_argument(n,type=P)
 p.add_argument('--source-root',type=P,default=ROOT);x=p.parse_args();ROOT=x.source_root.resolve();main(x.work.resolve(),x.stages.resolve(),x.cp.resolve())
