#!/usr/bin/env python3
"""Verify and materialize the four compact derived input fixtures beside their compressed originals.
Does not fetch anything or modify canonical world files. Refuses overwrite of mismatched bytes.
"""
import argparse,gzip,hashlib,json
from pathlib import Path
BASE=Path(__file__).resolve().parent
PINS=json.loads((BASE/'raw-sha256.json').read_text())

def materialize(verify_only=False):
 for name,meta in PINS.items():
  p=BASE/name;raw=gzip.decompress(p.read_bytes());assert hashlib.sha256(raw).hexdigest()==meta['rawSHA256'] and len(raw)==meta['rawBytes'],f'raw derived bytes changed: {name}'
  if not meta.get('materialize'):continue
  q=p.with_suffix('')
  if q.exists() and q.read_bytes()!=raw:raise RuntimeError(f'Refusing to overwrite different derived file {q.name}')
  if not verify_only and not q.exists():q.write_bytes(raw)
  print('verified',name,'→',q.name if not verify_only else '(no write)')
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--verify-only',action='store_true');a=p.parse_args();materialize(a.verify_only)
