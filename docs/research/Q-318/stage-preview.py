"""One real-UTC cold producer -> exact precomputed observer, disposable site.
No remote write, active workflow edit or deployment. Reuses proven Q310 gates."""
import sys,argparse,subprocess
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Q-310'))
import stage as st
from candidate import prepare
P=Path(__file__).resolve().parent
HEAD=st.os.environ.get('Q318_SOURCE_COMMIT','c3888bd6f06ceee62a2d12841b4d6a76094f13f8');st.need(bool(st.re.fullmatch('[a-f0-9]{40}',HEAD)),'pinned commit');st.HEAD=HEAD
p=argparse.ArgumentParser()
p.add_argument('repo',type=Path);p.add_argument('producer',type=Path);p.add_argument('producer_sha');p.add_argument('build',type=Path);p.add_argument('chain_sha');p.add_argument('runtime_site',type=Path);p.add_argument('scratch',type=Path);p.add_argument('--direct-root',type=Path);p.add_argument('--direct-root-proof',type=Path);p.add_argument('--playwright',required=True);p.add_argument('--chrome',required=True);args=p.parse_args()
r=args.repo.resolve();w=args.scratch.resolve();st.need(not w.is_relative_to(r) and not w.exists(),'fresh stage outside checkout');w.mkdir()
rb=st.raw(args.producer/'receipt.json');st.need(st.sha(rb)==args.producer_sha,'producer receipt external pin');rr=st.json.loads(rb);st.need(rr['status']=='PASS' and rr['schema'] in ('q318-cold-producer-receipt-v1','q325-producer-receipt-v1') and rr['sourceCommit']==HEAD,'cold producer contract')
cb=st.raw(args.build/'chain.json');st.need(st.sha(cb)==args.chain_sha,'chain pin');chain=st.json.loads(cb);st.need(chain['producerReceiptSHA']==args.producer_sha and chain['presentationSHA']==rr['presentation']['manifestSha256'] and chain['rawProofSHA']==rr['raw']['proofSha256'],'producer chain')
gens=w/'generations';gens.mkdir();active=w/'current.json';old,oi=st.export_old(r,w,args.producer/'raw-sparse',rr['raw']['indexSha256'])
# Existing production inventory verifies baseline exactly, before replacement.
q=subprocess.check_output(['node','--input-type=module','-e',"import fs from 'node:fs'; import {checkInventory} from './.github/checkpoints/site.mjs';console.log(checkInventory(process.cwd(),process.argv[1],JSON.parse(fs.readFileSync(process.argv[2]))))",str(old),str(args.producer/'raw-sparse/index.json')],cwd=r,text=True).strip();st.need(int(q)==len(oi),'baseline canonical inventory')
st.sync_tree(old);oldp=st.seal(gens,old,oi,{'kind':'canonical old root','indexSHA':rr['raw']['indexSha256']});st.atomic(active,st.canonical(oldp));old=gens/oldp['generation']/'site'
try:
 shell=args.runtime_site/'docs/research/Q-308/view';shell_pin=st.metrics(st.files(shell))['sha256'];ptr=args.build/'release/prime-pointer.json'
 pins,receipt=prepare(args.runtime_site,[ptr],[chain['pointerSHA']],shell,shell_pin,old,w/'overlay')
 st.need(receipt['active']['release']==chain['release'] and receipt['bootSourceManifests'][0]['snapshots']==chain['presentationSHA'] and receipt['bootSourceManifests'][0]['rollups']==chain['rollupSHA'] and receipt['projectedRows'][0]==chain['projectedRows'],'boot full provenance')
 if args.direct_root:
  d=st.json.loads(st.raw(args.direct_root_proof));st.need(d['status']=='PASS' and d['sourceSHA']==st.sha(st.raw(shell/'index.html')) and d['rootSHA']==st.sha(st.raw(args.direct_root)) and d['noRedirect'],'direct root proof')
  f=w/'overlay/index.html';st.shutil.copyfile(args.direct_root,f);pins['index.html']=st.pin(f);receipt['directRoot']=d
 receipt['coldProducerChain']=chain;receipt['coldProducerReceiptSHA']=args.producer_sha;receipt['chainSHA']=args.chain_sha
 ni=st.overlay(old,oi,w/'overlay',pins,w/'candidate')
 utc=rr['plan']['asOf'];t=st.clock_ready(receipt['active'],utc);st.need(t==rr['presentation']['currentUtcMs'],'current UTC')
 b=subprocess.check_output(['node',str(P/'static-smoke.cjs'),str(w/'candidate'),utc,chain['release'],args.playwright,args.chrome,str(args.build/'release/rows.json.gz'),'direct' if args.direct_root else 'redirect'],text=True,timeout=240)
 smoke=st.json.loads(b.strip());st.need(smoke['status']=='PASS' and int(smoke['current']['modelMs'])==rr['presentation']['currentModelMs'] and int(smoke['current']['utcMs'])==rr['presentation']['currentUtcMs'],'exact baked current mismatch')
 newp=st.seal(gens,w/'candidate',ni,receipt);st.verify_generation(gens,newp,ni)
 # No pointer promotion by default. The verified candidate is the preview, not
 # the authoritative local old root, and no Pages operation is performed.
 report=dict(status='PASS-local-preview',authority='none; do not publish from this script',head=HEAD,old=st.metrics(oi),candidate=st.metrics(ni),oldPointer=oldp,candidatePointer=newp,receipt=receipt,browser=smoke,previewSite=str(gens/newp['generation']/'site'))
 st.need(st.json.loads(st.raw(active))==oldp,'old pointer unexpectedly changed')
except Exception as e:
 st.need(st.json.loads(st.raw(active))==oldp,'old pointer unexpectedly changed');st.verify_generation(gens,oldp,oi)
 report=dict(status='REJECT-old-retained',head=HEAD,old=st.metrics(oi),oldPointer=oldp,error=str(e))
(w/'stage-receipt.json').write_text(st.json.dumps(report,indent=2));print(st.json.dumps(report,indent=2))
if report['status']!='PASS-local-preview':raise SystemExit(1)
