"""Full integration of actual pinned root and candidate. Local only."""
import argparse,subprocess,datetime
from stage import *
from candidate import prepare
p=argparse.ArgumentParser();p.add_argument('repo',type=Path);p.add_argument('scratch',type=Path);p.add_argument('checkpoints',type=Path);p.add_argument('checkpoint_sha');p.add_argument('--site',type=Path);p.add_argument('--pointer',type=Path,action='append');p.add_argument('--pointer-sha',action='append');p.add_argument('--shell',type=Path);p.add_argument('--shell-sha');p.add_argument('--out',type=Path,required=True);p.add_argument('--producer-chain',type=Path,action='append');p.add_argument('--producer-chain-sha',action='append');p.add_argument('--producer-receipt',type=Path,action='append');p.add_argument('--test-utc');p.add_argument('--playwright');p.add_argument('--chrome');a=p.parse_args()
r=a.repo.resolve();w=a.scratch.resolve();need(not w.exists(),'fresh disposable path required');need(not w.is_relative_to(r),'outside checkout only');w.mkdir()
gens=w/'generations';gens.mkdir();active=w/'current.json';old,oi=export_old(r,w,a.checkpoints,a.checkpoint_sha)
prod=subprocess.check_output(['node','--input-type=module','-e',"import fs from 'node:fs'; import {checkInventory} from './.github/checkpoints/site.mjs';console.log(checkInventory(process.cwd(),process.argv[1],JSON.parse(fs.readFileSync(process.argv[2]))))",str(old),str(a.checkpoints/'index.json')],cwd=r,text=True).strip()
need(int(prod)==len(oi),'actual production inventory mismatch');sync_tree(old)
oldp=seal(gens,old,oi,{'kind':'actual HEAD old with observed HTTPS checkpoints','indexSHA':a.checkpoint_sha});atomic(active,canonical(oldp));old=gens/oldp['generation']/'site'
report=dict(head=HEAD,old=metrics(oi),oldPointer=oldp,productionInventoryChecks=int(prod),checkpointIndex=json.loads(raw(a.checkpoints/'index.json')),candidate=None)
if a.site:
 try:
  pins,receipt=prepare(a.site,a.pointer,a.pointer_sha,a.shell,a.shell_sha,old,w/'overlay')
  if a.producer_chain:
   need(len(a.producer_chain)==len(a.producer_chain_sha)==len(a.pointer_sha)==len(a.producer_receipt),'producer chain count')
   chains=[]
   for f,h,ph,rid,rf in zip(a.producer_chain,a.producer_chain_sha,a.pointer_sha,receipt['releaseIds'],a.producer_receipt):
    b=raw(f);need(sha(b)==h,'external producer chain SHA');c=json.loads(b);need(c['pointerSHA']==ph and c['release']==rid,'producer to staged pointer binding');rb=raw(rf);need(sha(rb)==c['producerReceiptSHA'],'producer receipt SHA');rr=json.loads(rb);need(rr['status']=='PASS' and rr['presentation']['manifestSha256']==c['presentationSHA'] and rr['raw']['proofSha256']==c['rawProofSHA'],'producer receipt lineage');c['currentModelMs']=rr['presentation']['currentModelMs'];c['currentUtcMs']=rr['presentation']['currentUtcMs'];chains.append(c)
   need(chains[-1]['generatedUtc']==receipt['active']['generatedUtc'],'producer current timestamp mismatch')
   for c,b,n in zip(chains,receipt['bootSourceManifests'],receipt['projectedRows']):need(b['snapshots']==c['presentationSHA'] and b['rollups']==c['rollupSHA'] and n==c['projectedRows'],'boot producer lineage/row count')
   receipt['producerChains']=chains;receipt['producerChainSHA']=a.producer_chain_sha
  ni=overlay(old,oi,w/'overlay',pins,w/'candidate')
  # Validate actual readiness within its controlled test clock before selection.
  need(a.test_utc and a.playwright and a.chrome,'browser readiness required')
  now=clock_ready(receipt['active'],a.test_utc)
  b=subprocess.check_output(['node',str(Path(__file__).with_name('smoke.cjs')),str(w/'candidate'),a.test_utc,receipt['active']['release'],a.playwright,a.chrome],text=True,timeout=90)
  smoke=json.loads(b.strip());need(smoke['status']=='PASS','browser readiness')
  if a.producer_chain:
   c=receipt['producerChains'][-1];need(now==c['currentUtcMs'] and int(smoke['state']['frame'])==c['currentModelMs'] and int(smoke['state']['utc'])==c['currentUtcMs'],'exact Q309 current cursor not rendered')
  newp=seal(gens,w/'candidate',ni,receipt)
  need(verify_generation(gens,newp,ni)['receipt']==receipt,'receipt seal')
  before=raw(active)
  def fault(f):
   def hook(x):
    if x==f:raise OSError('injected '+f)
   return hook
  x=switch(active,gens,newp,fault('before_replace'));need(x=='retained-old' and raw(active)==before,'old live after fault')
  y=switch(active,gens,newp,fault('after_replace'));need(y=='committed-after-reconcile' and json.loads(raw(active))==newp,'new exact after ambiguity')
  z=switch(active,gens,oldp);need(z=='committed' and raw(active)==before,'rollback')
  new=gens/newp['generation']/'site'
  # Exact unchanged bytes for every original old path except root index.
  need(all(pin(new/k)==v for k,v in oi.items() if k!='index.html'),'old direct paths')
  need(pin(new/'legacy-index.html')==oi['index.html'],'legacy index exact')
  report['candidate']=dict(metrics=metrics(ni),receipt=receipt,pointer=newp,overlay=metrics(pins),unchangedOldPaths=len(oi)-1,retainedLegacyIndex=True,switchOutcomes=[x,y,z],browser=smoke,finalPointer=json.loads(raw(active)))
 except Exception as e:
  need(json.loads(raw(active))==oldp,'candidate rejected after pointer changed; manual recovery')
  report['candidateRejected']=str(e);report['fallbackVerified']=verify_generation(gens,oldp,oi)['inventory']
a.out.write_text(json.dumps(report,indent=2,ensure_ascii=False))
print(json.dumps({k:v for k,v in report.items() if k!='checkpointIndex'},indent=2))
