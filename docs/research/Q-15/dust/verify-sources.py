#!/usr/bin/env python3
"""Verify public source files and optionally rebuilt raw sample archive before analysis."""
import argparse,hashlib,json,sys
from pathlib import Path
from extract import read
H=Path(__file__).parent
sha=lambda b:hashlib.sha256(b).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--work',type=Path,default=H/'working');p.add_argument('--archive',type=Path);a=p.parse_args()
 m=json.loads((H/'source-manifest.json').read_text())
 if a.archive:
    assert sha(a.archive.read_bytes())==m['archiveSHA256']
    assert sum(1 for _ in read(a.archive))==m['records']
    print('Exact raw sample archive SHA and selected records verified.')
 else:
    for n,z in m['fetchSources'].items():
        b=(a.work/n).read_bytes();assert z['bytes']==len(b) and z['sha256']==sha(b),n
    print('All',len(m['fetchSources']),'public source files exactly verified.')
if __name__=='__main__':main()
