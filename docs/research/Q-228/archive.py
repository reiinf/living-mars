#!/usr/bin/env python3
"""Compact measured evidence, no generated datasets or protected artifacts."""
from pathlib import Path as P
import gzip,sys,shutil
H=P(__file__).resolve().parent;w=P(sys.argv[1])
for a,b in [('assembly.json','assembly.json.gz'),('resources.json','browser-verification.json.gz'),('motion.json','motion-verification.json.gz')]:
 data=gzip.compress((w/a).read_bytes(),mtime=0);assert len(data)<900000;(H/b).write_bytes(data)
for name in ['unit-verification.json','settle-guard.json']:
 shutil.copyfile(w/name,H/name)
