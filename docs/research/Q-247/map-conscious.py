#!/usr/bin/env python3
"""Additional conservative projection with header-labeled geospatial NPZ kept and explicit 404 guidance."""
import argparse,gzip,json
from pathlib import Path as P
import project as Q
A=Q.A
def main(root,work,head,out):
 full=work/'full';candidate=work/'candidate';conservative=work/'conservative';dst=work/'map-conscious';proof=Q.make(full,dst,root,head,'map-conservative',True)
 inv=A.inventory(full);got=A.inventory(dst);a=A.inventory(candidate);b=A.inventory(conservative)
 # Every old route retained by either prior candidate still has exact bytes. Only archive index/404 generated.
 keep={n:v for n,v in b.items() if not n.startswith(Q.ARCHIVE)}
 assert all(got[n]==v for n,v in keep.items());assert all(got[n]==v for n,v in a.items() if not n.startswith(Q.ARCHIVE))
 omitted=proof['projection']['removedInventory'];assert omitted and not set(omitted)&set(proof['geometryHeaderProtected'])
 recovered=work/'map-recovered';rep=Q.recover(dst,recovered,root,head,inv);assert A.inventory(recovered)==inv
 record={'status':'PASS','projection':proof['projection'],'groups':proof['groups'],'geometryHeaderProtected':proof['geometryHeaderProtected'],'recovery':rep,'oldCandidateSubset':True,'oldConservativeSubset':True,'strictRoutePreserving':False}
 out.write_bytes(gzip.compress(A.pack(record),compresslevel=9,mtime=0));print(json.dumps(record['projection']|{'removedInventory':len(omitted)}))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('root',type=P);p.add_argument('work',type=P);p.add_argument('out',type=P);p.add_argument('--head',required=True);x=p.parse_args();main(x.root.resolve(),x.work.resolve(),x.head,x.out.resolve())
