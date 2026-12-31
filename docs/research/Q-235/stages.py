#!/usr/bin/env python3
"""Independent Q228 full conversion control including cold generation; scratch only."""
import argparse, importlib.util, json
from pathlib import Path as P
H=P(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q228',H.parent/'Q-228/integrate.py');q=importlib.util.module_from_spec(s);s.loader.exec_module(q)
def main(root,work,producer,head):
 assert not work.exists();work.mkdir();raw=work/'raw';raw.mkdir()
 for n in range(1,9):
  name=['cold','warm'][n-1] if n<=2 else 'day'+str(n);p=producer/name
  old=q.q210.pointer(raw);lease=q.sha((raw/'active.json').read_bytes()) if old else None
  report=q.q210.create_release(root,p/'snapshots',p/'rollups',raw,head,lease,not old,True)
  dest=work/('candidate' if n==2 else 'gen'+str(n))
  stage=q.convert(raw,dest,True) if n in (1,2,3,4,8) else {}
  (work/(name+'.json')).write_text(json.dumps({'generation':n,'report':report,'stage':stage},indent=2)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 for n in ('root','work','producer'):p.add_argument(n,type=P)
 p.add_argument('--head',required=True);x=p.parse_args();main(x.root.resolve(),x.work.resolve(),x.producer.resolve(),x.head)
