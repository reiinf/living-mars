#!/usr/bin/env python3
"""Actual full source stage and optional route projection; no deploy."""
import argparse,gzip,json,os,shutil,subprocess
from pathlib import Path as P
import project as Q
A=Q.A;R=A.R;H=Q.H
def main(root,base,preview,checkpoint,work,head):
 work.mkdir(exist_ok=True);g=Q.source_map(root,head,base);proof={'source':{'commit':head,'files':len(g[0]),'bytes':sum(v['bytes'] for v in g[0].values()),'inventorySha256':A.sha(A.pack(g[0]))}}
 full=work/'full';shutil.copytree(base,full);shutil.copytree(checkpoint,full/A.Q);(full/A.V).parent.mkdir();shutil.copytree(preview,full/A.V)
 fullinv=A.inventory(full);proof['full']={'files':len(fullinv),'bytes':sum(v['bytes'] for v in fullinv.values()),'digest':A.sha(A.pack(fullinv)),'preview':A.verified(full)}
 # Strict preserves every route and no archive route is injected. Project copies only existing bytes.
 strict=work/'strict';p0=Q.make(full,strict,root,head,'strict');assert A.inventory(strict)==fullinv
 proof['strict']=p0['projection'];shutil.rmtree(strict) # private scratch copy only
 # Both optional projections preserve all HTML, source text, map/data and explicit links, but not every old NPZ path.
 candidate=work/'candidate';p=Q.make(full,candidate,root,head,'candidate',True)
 conservative=work/'conservative';pc=Q.make(full,conservative,root,head,'conservative',True)
 for v in (p,pc):
  assert not v['explicitLinkedOmitted'] and not v['browserReferencedOmitted'] and not v['namedMarkdownOmitted'] and not v['mapDataOmitted']
  assert v['projection']['removedRoutes']==len(v['projection']['removedInventory']) and v['projection']['removedRoutes']>0
 proof['graph']=p
 proof['conservative']=pc['projection']
 # Exact root+preview from candidate plus omitted Git blobs; independent full restore.
 recovered=work/'recovered';proof['recovery']=Q.recover(candidate,recovered,root,head,fullinv);assert A.inventory(recovered)==fullinv
 # Every existing HTML entry, all data and assets, explicit linked files byte identical.
 def check_paths(actual,paths):
  inv=A.inventory(actual);return sum(inv[n]==fullinv[n] for n in paths)
 protected=[n for n in fullinv if n.startswith(('assets/','data/',A.V)) or n.endswith(('.html','.md','.js','.mjs','.css','.json'))]
 proof['protected']=len(protected);assert check_paths(candidate,protected)==len(protected) and check_paths(conservative,protected)==len(protected)
 # Original Q240 preview retains every exact path; old edition/data pins unaffected.
 proof['oldEdition']=R.pointer(full/A.V)['previous'];assert R.inv(full/A.V)==R.inv(candidate/A.V)==R.inv(conservative/A.V)
 # Candidate archive index pinned source routes; no phantom claims that old URLs survive.
 source=g[1];removed=p['projection']['removedInventory'];links=json.loads((candidate/Q.ARCHIVE/'index.json').read_bytes())['entries'];assert len(links)==len(removed)
 for x in links:
  n=x['path'];v=removed[n];assert x['gitBlob']==source[n] and x['sha256']==v['sha256'] and x['bytes']==v['bytes'] and x['downloadUrl'].startswith('https://raw.githubusercontent.com/reiinf/living-mars/'+head+'/') and not (candidate/n).exists() and (full/n).exists()
 # Refuse unacknowledged optional mode.
 try:Q.make(full,work/'unapproved',root,head,'candidate',False)
 except Exception as e:proof['unapprovedRejected']=str(e)
 else:raise AssertionError('optional migration was not rejected')
 proof['status']='PASS';proof['liveChanged']=False;proof['IXChanged']=False
 # compact deterministic proof; graph full omitted inventory gzip.
 (work/'evidence.json.gz').write_bytes(gzip.compress(A.pack(proof),compresslevel=9,mtime=0))
 print(json.dumps({'strict':proof['strict'],'groups':p['groups'],'candidate':p['projection']|{'removedInventory':len(removed)},'conservative':pc['projection']|{'removedInventory':len(pc['projection']['removedInventory'])},'recovery':proof['recovery']}))
 # Retain site copies for actual browser test.
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('root','base','preview','checkpoint','work'):p.add_argument(n,type=P)
 p.add_argument('--head',required=True);x=p.parse_args();main(x.root.resolve(),x.base.resolve(),x.preview.resolve(),x.checkpoint.resolve(),x.work.resolve(),x.head)
