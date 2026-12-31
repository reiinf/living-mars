#!/usr/bin/env python3
"""Actual Q228 build/restore, local dry-run of hosted transport; no real gh api writes.
Date overrides only here, never in prepare.sh. Tested git source commits are real.
"""
import argparse, contextlib, hashlib, importlib.util, json, os, shutil, subprocess, sys, tarfile, tempfile, time, urllib.request
from pathlib import Path as P
H=P(__file__).resolve().parent;ROOT=H.parents[2]
sys.path.insert(0,str(H.parent/'Q-229'))
import archive as A,remote as G
from harness import Remote
s=importlib.util.spec_from_file_location('q235build',H/'build.py');B=importlib.util.module_from_spec(s);s.loader.exec_module(B)
R=B.R
def git(root,*args):return subprocess.check_output(['git','-C',str(root),*args],text=True).strip()
def rows(site):
 r=site/A.V;return R.rows_of(r,R.pointer(r)['active'])
def rowdigest(rr):return A.sha(A.pack([[k,rr[0][k],rr[2][k]] for k in sorted(rr[0])]))
def full_tar(site,out):
 subprocess.run(['tar','--format=posix','-C',str(site),'-cf',str(out),'.'],check=True)
 inv={}
 with tarfile.open(out,'r|') as t:
  for m in t:
   n=m.name.removeprefix('./')
   if m.isdir():continue
   assert m.isfile() and n not in inv and A.pathok(n)
   f=t.extractfile(m);h=hashlib.sha256();count=0
   for b in iter(lambda:f.read(1024*1024),b''):count+=len(b);h.update(b)
   assert count==m.size;inv[n]={'bytes':count,'sha256':h.hexdigest()}
 assert inv==A.inventory(site)
 return {'tarBytes':out.stat().st_size,'files':len(inv),'tarSha256':A.digest(out),'inventorySha256':A.sha(A.pack(inv))}
def main(work,oldroot,producer,stages,cp,runtime):
 work.mkdir(exist_ok=True);start=time.monotonic();checks=[];proof={}
 def ok(name,fn):
  v=fn();checks.append({'check':name,'result':'PASS'});return v
 def no(name,fn):
  try:fn()
  except Exception as e:checks.append({'check':name,'result':'REJECTED','reason':str(e)[:250]});return
  raise AssertionError('NOT rejected '+name)
 h1=git(oldroot,'rev-parse','HEAD');h2=git(ROOT,'rev-parse','HEAD');assert h1!=h2 and git(ROOT,'rev-parse','HEAD^')==h1
 files=git(ROOT,'diff','--name-only',h1,h2).splitlines();assert files and all(n.startswith('docs/research/') or n=='BACKLOG.md' for n in files)
 proof['source']={'old':h1,'new':h2,'oldTree':git(ROOT,'rev-parse',h1+'^{tree}'),'newTree':git(ROOT,'rev-parse',h2+'^{tree}'),'changedPaths':files,'oldPhysics':git(ROOT,'rev-parse',h1+':src'),'newPhysics':git(ROOT,'rev-parse',h2+':src')}
 assert proof['source']['oldPhysics']==proof['source']['newPhysics']
 ok('real detached old Git lease',lambda:R.verify_source(oldroot,h1,True));ok('real current Git lease',lambda:R.verify_source(ROOT,h2,True))
 no('wrong source lease at actual current checkout',lambda:R.verify_source(ROOT,h1,True))
 # Reuse actual Q229 verified Git archive builder for both source commits.
 oldbase=work/'old-base';newbase=work/'new-base';A.gitbase(ROOT,h1,oldbase);A.gitbase(ROOT,h2,newbase)
 ib1=A.inventory(oldbase);ib2=A.inventory(newbase);assert sorted(set(ib1)^set(ib2))==sorted(n for n in files if n.split("/")[0] in A.ROOTS) # BACKLOG is outside public allowlist
 proof['rootInventories']=[{'source':h,'files':len(i),'bytes':sum(x['bytes'] for x in i.values()),'digest':A.sha(A.pack(i))} for h,i in ((h1,ib1),(h2,ib2))]
 r=Remote();G.api=r.api;G.get_page=r.get;orig_live=G.live;orig_verify=G.verify_live;orig_run=subprocess.run
 G.live=lambda _get=None:orig_live(r.get);G.verify_live=lambda m:orig_verify(m,r.get);G.observed=lambda m,attempts=25:G.verify_live(m)
 gh_calls=[]
 def fake_run(args,*a,**k):
  if args[0]!='gh':return orig_run(args,*a,**k)
  gh_calls.append(args[1:3])
  if args[:3]==['gh','release','create']:
   z=P(args[4].split('#')[0]);m=A.read_marker(z.parent/'marker.json');assert args[3]==G.tag(m) and args[args.index('--target')+1]==m['sourceCommit'] and '--latest=false' in args
   assert G.tag(m) not in r.tags;r.release(m,z);return subprocess.CompletedProcess(args,0)
  if args[:3]==['gh','release','download']:
   h=args[3].removeprefix('lm09-archive-');dst=P(args[args.index('--output')+1])
   with urllib.request.urlopen(r.url+'archive/'+h,timeout=40) as res,dst.open('xb') as f:shutil.copyfileobj(res,f)
   return subprocess.CompletedProcess(args,0)
  raise AssertionError('Unexpected gh command (no real calls) '+str(args[:3]))
 G.subprocess.run=fake_run
 env=dict(os.environ,NODE_PATH=str(runtime/'node_modules'),MARS_CHECKPOINT_CHROMIUM=str(runtime/'chrome-headless-shell-linux64/chrome-headless-shell'))
 def server_compute(name,when,prior,cpn):
  d=work/name
  with (work/(name+'.log')).open('w') as f:orig_run(['node',str(ROOT/'docs/research/Q-210/produce.mjs'),str(d),when,str(prior),str(cp/f'cp{cpn}')],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
  return d,json.loads((d/'proof.json').read_bytes())
 def mk(n,root,base,h,pr,prev,calc):
  # Same shape as prepare.sh: exact Git base + server Q21 stage, Q228 incremental build.
  b=work/f'base{n}';shutil.copytree(base,b);shutil.copytree(cp/f'cp{n}',b/A.Q)
  site=work/f'site{n}';build=B.build(root,b,calc/'snapshots',calc/'rollups',pr/A.V if pr else None,site,h,True);shutil.rmtree(b)
  control=work/f'control{n}';control.mkdir();z=control/'lm09-archive.zip';m=A.seal(site,h,A.sha(A.pack(prev)) if prev else None,z);(control/'marker.json').write_bytes(A.pack(m));(site/A.MARK).write_bytes(A.pack(m))
  ref,ld=G.ledger();(control/'state.json').write_bytes(A.pack({'ref':ref,'ledger':ld}))
  return site,z,m,build
 def confirmation(op,m,z):
  state=z.parent/'state.json';marker=z.parent/'marker.json';before=sys.argv;sys.argv=['remote.py','confirm',str(state),str(marker),op,r.main]
  try:G.main()
  finally:sys.argv=before
 def download_restore(m,base,name):
  z=work/(name+'.zip');G.download(m,z);dst=work/name;rp=A.restore(z,m,base,dst);return dst,rp
 def compare_site(site,other):
  r0=rows(site);r1=R.rows_of(other,R.pointer(other)['active']);assert r0==r1
  d0=R.read_edition(site/A.V,R.pointer(site/A.V)['active']);d1=R.read_edition(other,R.pointer(other)['active'])
  assert d0['files']==d1['files'] and d0['sharedAssets']==d1['sharedAssets'] and d0['sharedChunks']==d1['sharedChunks']
  return {'frames':len(r0[0]),'archiveRows':len(r0[1]),'rollups':len(r0[2]),'rowDigest':rowdigest(r0),'manifest':d0['manifestSha256'],'moduleInventory':A.sha(A.pack(d0['files']))}
 # Real current legacy seed on remote before empty bootstrap.
 legacy=work/'legacy';shutil.copytree(H.parent/'Q-210/public-checkpoint',legacy/A.Q);r.site=legacy;r.main=h1
 s1,z1,m1,b1=mk(1,oldroot,oldbase,h1,None,None,producer/'cold')
 proof['cold']=ok('full bootstrap Q228 same module/asset/chunk bytes as independent conversion',lambda:compare_site(s1,stages/'gen1'))
 t1=A.ms(m1['detail']['generatedUtc'])+60000
 ok('first source and public empty preview guard',lambda:G.preflight(None,None,m1,'advance',h1,t1))
 ok('durable release create and same exact readback before deploy',lambda:G.upload(m1,z1))
 # Failed deploy leaves ledger absent; then observed correct site confirms.
 no('upload alone cannot confirm failed deployment',lambda:G.verify_live(m1));assert G.ledger()==(None,None)
 r.site=s1;ok('postdeploy actual marker/pointer/key modules and Q21 shards',lambda:G.verify_live(m1));ok('confirmation CLI bootstrap',lambda:confirmation('advance',m1,z1));l1,ld1=G.ledger()
 r.artifacts['run1']=z1;r.expire();assert not r.artifacts
 restored1,p1=ok('fresh runner full exact source and remote archive bootstrap restore',lambda:download_restore(m1,oldbase,'restored1'));assert A.inventory(restored1)==A.inventory(s1);proof['restore1']=p1
 no('old ZIP cannot use new pinned source',lambda:A.restore(work/'restored1.zip',m1,newbase,work/'wrong-source'))
 # Actual next run receives only recovered old snapshot chunks; current Q21 seed produced separately.
 prior1=work/'prior1';R.unpack_for_producer(restored1/A.V,prior1)
 c2,p2=server_compute('computed2','2027-01-01T09:36:34.000Z',prior1,2);proof['producer2']=p2
 r.main=h2;s2,z2,m2,b2=mk(2,ROOT,newbase,h2,restored1,m1,c2)
 proof['warm']=ok('incremental recovery Q228 exact independent warm conversion',lambda:compare_site(s2,stages/'candidate'))
 assert b2['retained'][1]==b1['active']
 t2=A.ms(m2['detail']['generatedUtc'])+60000
 no('new actual main HEAD rejects stale old source lease',lambda:G.preflight(l1,m1,m2,'advance',h1,t2))
 ok('new real Git source same physics and shell, prior ID retained',lambda:G.preflight(l1,m1,m2,'advance',h2,t2))
 # Local standard Pages tar + detached control hash. Check every tar leaf and source-bound marker.
 proof['pagesArtifact']=ok('exact full site tar artifact inventory with hidden .nojekyll',lambda:full_tar(s2,work/'pages.tar'))
 control=z2.parent;proof['control']={'markerSha256':A.digest(control/'marker.json'),'stateSha256':A.digest(control/'state.json'),'zipSha256':A.digest(z2)}
 assert proof['control']['markerSha256']==A.sha(A.pack(m2)) and proof['control']['zipSha256']==m2['archiveSha256']
 # Detached control and actual archive upload/readback.
 ok('second exact durable readback',lambda:G.upload(m2,z2));r.artifacts['run2']=z2;r.expire()
 no('old artifact expiry does not invent a successful new deploy',lambda:G.verify_live(m2));assert G.ledger()[0]==l1
 r.fault='corrupt-asset';no('same-length corruption remote durable ZIP rejected',lambda:G.download(m2,work/'corrupt.zip'));r.fault=None
 t=G.tag(m2);r.tags[t]=h1;no('moved source tag rejects remote durable ZIP',lambda:G.download(m2,work/'wrong-tag.zip'));r.tags[t]=h2
 # Visible new deployment but failed confirmation; stale ledger must block.
 r.site=s2;no('public ahead vs stale ledger guard rejects rerun',lambda:G.preflight(l1,m1,m2,'advance',h2,t2))
 ok('confirm via actual reconcile CLI only after exact public/readback',lambda:confirmation('reconcile',m2,z2));l2,ld2=G.ledger()
 no('stale previous ledger CAS rejected',lambda:G.cas(l1,ld1,m2))
 restored2,p2r=ok('archive source transition full recovered stage',lambda:download_restore(m2,newbase,'restored2'));assert A.inventory(restored2)==A.inventory(s2);proof['restore2']=p2r
 # Byte-exact old frame's code and descriptor still resident; its URL pins remain valid while warm data active.
 d1=R.read_edition(restored1/A.V,b1['active']);d2old=R.read_edition(restored2/A.V,b1['active']);assert d1==d2old and R.inv(restored1/A.V/'releases'/b1['active'])==R.inv(restored2/A.V/'releases'/b1['active'])
 proof['priorPins']={'oldEdition':b1['active'],'oldSource':h1,'pinManifest':d1['manifestSha256'],'pinRollups':d1['files']['data/snapshots/rollups/manifest.json']['sha256'],'preservedExact':True}
 # Explicit repair after missing public marker, using same confirmed prior daily checkpoint; no simulation.
 r.fault='missing-marker';ok('explicit repair guard with confirmed pointer despite missing marker',lambda:G.preflight(l2,m2,m2,'repair',h2,t2+6*86400000));r.fault=None
 prior2=work/'prior2';R.unpack_for_producer(restored2/A.V,prior2)
 c8,p8=server_compute('computed8','2027-01-07T09:36:34.000Z',prior2,8);proof['producer8']=p8
 s8,z8,m8,b8=mk(8,ROOT,newbase,h2,restored2,m2,c8);t8=A.ms(m8['detail']['generatedUtc'])+60000
 # Sequential independent Q210 day8 from public preserved seed must match all bytes/records.
 expected=stages/'gen8'
 for _ in range(120):
  if (expected/'active.json').exists():break
  time.sleep(2)
 assert expected.exists()
 proof['late']=ok('late direct catch-up Q228 equals sequential day8 all frame/rollup bytes',lambda:compare_site(s8,expected))
 proof['late']['gapHours']=(A.ms(m8['detail']['generatedUtc'])-m2['detail']['coverageEndMs'])/3600000
 assert proof['late']['gapHours']>24
 no('expired prior cannot be deployed as new candidate',lambda:G.preflight(l2,m2,m2,'advance',h2,t8))
 ok('fresh late source catches up after skipped schedules',lambda:G.preflight(l2,m2,m8,'advance',h2,t8))
 ok('durable late upload and exact readback',lambda:G.upload(m8,z8));r.site=s8;ok('late manifest/public checkpoint confirmed',lambda:G.verify_live(m8))
 ok('late confirmation via CLI',lambda:confirmation('advance',m8,z8));l8,_=G.ledger()
 restored8,p8r=ok('late recovery full exact source and remote ZIP',lambda:download_restore(m8,newbase,'restored8'));assert A.inventory(restored8)==A.inventory(s8);proof['restore8']=p8r
 # Prior warm edition remains byte exact after restoration and leap.
 assert R.inv(restored2/A.V/'releases'/b2['active'])==R.inv(restored8/A.V/'releases'/b2['active'])
 proof['late']['historicalOverlap']=b8['overlap'];proof['late']['preservedWarmEdition']=b2['active']
 proof['archives']=[{'bytes':m['archiveBytes'],'sha256':m['archiveSha256'],'marker':m,'siteBytes':sum(v['bytes'] for v in A.inventory(site).values()),'siteFiles':len(A.inventory(site))} for m,site in ((m1,s1),(m2,s2),(m8,s8))]
 sizes=[v['bytes'] for v in proof['archives']];proof['storage']={'lastArchiveBytes':sizes[-1],'fixed30DaysBytes':sizes[-1]*30,'fixed365DaysBytes':sizes[-1]*365,'maxCap30DaysBytes':A.MAXZIP*30,'maxCap365DaysBytes':A.MAXZIP*365,'siteMaxBudget':A.MAXSITE,'pages1GBRemainingBytes':1_000_000_000-proof['archives'][-1]['siteBytes'],'actualGrowthNotLinearForecast':True}
 proof['transport']={'ghCalls':gh_calls,'localHTTPRequests':r.requests,'localHTTPBytes':r.bytes,'durableReleases':len(r.assets),'expiredArtifacts':len(r.artifacts),'realGitHubWrites':0};proof['builds']=[b1,b2,b8];proof['checks']=checks;proof['elapsedSeconds']=time.monotonic()-start;proof['status']='PASS'
 (work/'hosted-evidence.json').write_text(json.dumps(proof,indent=2)+'\n');print(json.dumps({'checks':len(checks),'late':proof['late'],'storage':proof['storage']}))
 r.server.shutdown();G.subprocess.run=orig_run
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('work','oldroot','producer','stages','cp','runtime'):p.add_argument(n,type=P)
 p.add_argument('--source-root',type=P,default=ROOT);x=p.parse_args();ROOT=x.source_root.resolve();main(*(getattr(x,k).resolve() for k in ('work','oldroot','producer','stages','cp','runtime')))
