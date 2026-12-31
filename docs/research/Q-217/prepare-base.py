#!/usr/bin/env python3
"""Recreate pinned public Git tree with read-only inputs. No network or source writes."""
import argparse,shutil,json
from pathlib import Path as P
from patch import H,module
R=module('tree',H.parent/'Q-210/source-tree.py')
a=argparse.ArgumentParser();a.add_argument('source',type=P);a.add_argument('dest',type=P);a.add_argument('--blobs',type=P);x=a.parse_args();assert not x.dest.exists();x.dest.mkdir(parents=True)
for name,(h,n) in R.expected().items():
 p=x.source/name
 if not p.is_file() or p.stat().st_size!=n or R.digest('blob',p.read_bytes())!=h:
  assert x.blobs is not None,('Exact pinned public Git blob required',name,h)
  p=x.blobs/h
 assert p.stat().st_size==n and R.digest('blob',p.read_bytes())==h,name
 t=x.dest/name;t.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,t)
print(json.dumps(R.verify_base(x.dest),indent=2))
