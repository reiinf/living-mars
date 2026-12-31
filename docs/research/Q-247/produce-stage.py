#!/usr/bin/env python3
"""Actual Q210 cold/warm -> Q228 -> Q234 stage; Q240 conversion in run.sh."""
import argparse,importlib.util
from pathlib import Path as P
def main(root,producer,work,head):
 s=importlib.util.spec_from_file_location('q234',root/'docs/research/Q-234/patch.py');q=importlib.util.module_from_spec(s);s.loader.exec_module(q);work.mkdir();raw=work/'raw';raw.mkdir()
 for n in ('cold','warm'):
  p=producer/n;old=q.q210.pointer(raw);lease=q.sha((raw/'active.json').read_bytes()) if old else None
  q.q210.create_release(root,p/'snapshots',p/'rollups',raw,head,lease,not old,True)
 q.q228.convert(raw,work/'q228',True);q.convert(work/'q228',work/'q234',True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('root','producer','work'):p.add_argument(n,type=P)
 p.add_argument('--head',required=True);x=p.parse_args();main(x.root.resolve(),x.producer.resolve(),x.work.resolve(),x.head)
