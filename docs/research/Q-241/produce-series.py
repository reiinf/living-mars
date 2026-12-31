#!/usr/bin/env python3
"""Construct one exact Q234 full conversion from actual Q210 producer, scratch only."""
import argparse,importlib.util,json
from pathlib import Path as P
def main(root,producer,q228work,work,n,head):
 s=importlib.util.spec_from_file_location('q234',root/'docs/research/Q-234/patch.py');q=importlib.util.module_from_spec(s);s.loader.exec_module(q)
 name=['cold','warm'][n-1] if n<=2 else 'day'+str(n);p=producer/name;raw=q228work/'raw';raw.mkdir(exist_ok=True)
 old=q.q210.pointer(raw);lease=q.sha((raw/'active.json').read_bytes()) if old else None
 report=q.q210.create_release(root,p/'snapshots',p/'rollups',raw,head,lease,not old,True)
 dest='candidate' if n==2 else 'gen'+str(n);control=q228work/dest;stage=q.q228.convert(raw,control,True);combined=q.convert(control,work/dest,True)
 result={'generation':n,'report':report,'stage':stage,'combined':combined};(work/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('root','producer','q228work','work'):p.add_argument(n,type=P)
 p.add_argument('n',type=int);p.add_argument('head');x=p.parse_args();main(x.root.resolve(),x.producer.resolve(),x.q228work.resolve(),x.work.resolve(),x.n,x.head)
