#!/usr/bin/env python3
"""Compact raw CPU profile nodes/samples and actual pan measurements."""
from pathlib import Path as P
import json,gzip,sys,hashlib,collections
work=P(sys.argv[1]);out=P(sys.argv[2]);data=json.load(open(work/(sys.argv[3]if len(sys.argv)>3 else 'cpu-results.json')));entries=[]
for r in data['results']:
 raw=(work/r['tracePath']).read_bytes();p=json.loads(gzip.decompress(raw));nodes={n['id']:n for n in p['nodes']};parent={}
 for n in p['nodes']:
  for c in n.get('children',[]):parent[c]=n['id']
 counts=collections.Counter()
 # Profiler sampled only pan + restored section; use sample delta weights,
 # not hitCount alone. (idle)/(program)/(garbage collector) explicit.
 for i,d in zip(p['samples'],p['timeDeltas']):counts[i]+=d
 def frame(id):
  n=nodes[id]['callFrame'];return {'fn':n['functionName'],'url':n['url'].split('/')[-1],'line':n['lineNumber']}
 agg=collections.Counter();stackAgg=collections.Counter();drawInclusive=0
 for id,us in counts.items():
  f=frame(id);agg[(f['fn'],f['url'],f['line'])]+=us
  stack=[];k=id;inDraw=False
  while k in nodes:
   q=frame(k);stack.append(q['fn'] or '(anonymous)');inDraw=inDraw or (q['fn']=='draw' and q['url']=='globe.js');k=parent.get(k)
  stackAgg[' > '.join(reversed(stack))]+=us
  if inDraw:drawInclusive+=us
 result={**r,'cpuRawSha256':hashlib.sha256(raw).hexdigest(),'cpu':{'startTime':p['startTime'],'endTime':p['endTime'],'nodes':p['nodes'],'samples':p['samples'],'timeDeltas':p['timeDeltas'],'drawInclusiveSampleUs':drawInclusive,'reliefSelfSampleUs':sum(v for k,v in agg.items()if k[0]in ('fastRelief','pairFine','pairCoarse') and k[1]=='globe.js'),'geometrySelfSampleUs':sum(v for k,v in agg.items()if k[0]=='geometry' and k[1]=='globe.js'),'drawObservedCount':len({x['serial'] for x in r['observations']['frames']})-1,'top':[{'fn':k[0],'url':k[1],'line':k[2],'sampleUs':v}for k,v in agg.most_common(30)],'stacks':[{'stack':k,'sampleUs':v}for k,v in stackAgg.most_common(30)]}}
 entries.append(result)
b=gzip.compress(json.dumps({'checks':data['checks'],'requests':data['requests'],'bytes':data['bytes'],'denied':data['denied'],'complete':data['complete'],'results':entries},separators=(',',':'),ensure_ascii=False).encode(),mtime=0);assert len(b)<900000;(out/(sys.argv[4]if len(sys.argv)>4 else 'cpu-profile.json.gz')).write_bytes(b)
