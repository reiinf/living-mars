#!/usr/bin/env python3
"""Extract last-year Q13 directional frost state from exact archived series SHA (no new run)."""
import csv,sys,hashlib,io,json,gzip
from pathlib import Path
expected='ac7d1f10a09fd2ee8982f5541eb57e362e4687099e84582ae09fe49392231be6'
raw=Path(sys.argv[1]).read_bytes();assert hashlib.sha256(raw).hexdigest()==expected
r=list(csv.reader(io.StringIO(raw.decode())));assert len(r)==688 and len(r[0])==147
out={'sourceSeriesSHA256':expected,'method':'Q13 directional last Martian year, model preceding completed step frost kg/m2; no data observed frost claims. Frozen for all variants.', 'rows':[]}
for a in r[1:]:out['rows'].append([float(a[1]),*[float(a[3+4*i+3]) for i in range(36)]])
sys.stdout.buffer.write(gzip.compress((json.dumps(out,separators=(',',':'))+'\n').encode(),mtime=0))
