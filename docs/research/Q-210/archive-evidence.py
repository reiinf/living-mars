#!/usr/bin/env python3
"""Compact evidence from verified local artifacts, excluding giant stage/assets."""
import argparse,gzip,json
from pathlib import Path as P
import release as R
a=argparse.ArgumentParser();a.add_argument('work',type=P);x=a.parse_args();w=x.work
stores=[w/'site1-final/preview/lm09-full',w/'site2-final/preview/lm09-full',w/'day3/final-preview',w/'day4/final-preview']
paths=[w/'cold/proof.json',w/'warm/proof.json',w/'day3/proof.json',w/'day4/proof.json']
reports=[w/'site1-final.json',w/'site2-final.json',w/'day3/final-release.json',w/'day4/final-release.json']
def read(p):return json.loads(p.read_bytes())
gens=[];indexes=[]
for store,prod,rep in zip(stores,paths,reports):
 p,ds,paths_=R.validate_store(store);d=ds[0];i=p['active'];root=store/'releases'/i/'data/snapshots';rs,archive,rolls=R.rows_of(store,i)
 def compact(row):return R.sha(R.pack(row))
 records=[[k,rs[k]['utcMs'],compact(rs[k]),compact(rolls[k]),k in archive] for k in sorted(rs)]
 indexes.append({'id':i,'records':records})
 gens.append({'producer':read(prod),'stage':read(rep),'pointer':p,'descriptor':d,'snapshotManifest':read(root/'manifest.json'),'rollupManifest':read(root/'rollups/manifest.json')})
proof={'status':'PASS','scope':'Actual public Q21 restored; four exact local locked Chromium generation windows. No GitHub Pages deployment.',
       'generations':[{'producer':g['producer'],'stage':g['stage']} for g in gens],
       'sourceCold':read(w/'git-base-cold.json'),'sourceWarm':read(w/'git-base-warm.json'),
       'browserCold':read(w/'browser-cold-final.json'),'browserWarm':read(w/'browser-warm-final.json'),
       'legacyCold':read(w/'legacy-cold.log'),'guards':read(w/'guards-final.json')}
(R.H/'proof.json').write_text(json.dumps(proof,indent=2)+'\n')
def gz(n,x):(R.H/n).write_bytes(gzip.compress(R.pack(x),mtime=0))
gz('edition-evidence.json.gz',[{k:v for k,v in g.items() if k not in ('producer','stage')} for g in gens])
gz('record-hashes.json.gz',indexes)
print(json.dumps({'proofBytes':(R.H/'proof.json').stat().st_size,'editionBytes':(R.H/'edition-evidence.json.gz').stat().st_size,'recordHashBytes':(R.H/'record-hashes.json.gz').stat().st_size,'generationCounts':[len(x['records']) for x in indexes]}))
