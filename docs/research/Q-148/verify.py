"""Independent audit of observed public browser report + actual Node lifecycle package.
Browser metrics are a DOM report transcription, not a local browser emulator or raw-array audit."""
from pathlib import Path
import json,hashlib,gzip,statistics,math
P=Path(__file__).resolve().parent;Q=P.parent/'Q-142'
M=json.loads((Q/'manifest.json').read_text());W=json.loads((Q/'worker-packs.json').read_text());B=json.loads((P/'published-browser.json').read_text());L=json.loads((P/'node-lifecycle.json').read_text());N=json.loads((Q/'node-results.json').read_text());count=0
def ck(v,k):
 global count
 assert v,k;count+=1
def sha(x):return hashlib.sha256(x).hexdigest()
for f,h in json.loads((P/'source-sha.json').read_text()).items():ck(sha((Q/f).read_bytes())==h,'Q142 local dependency SHA')
def raw(meta):
 p=Q/meta.get('pack',meta['file']);x=p.read_bytes()
 if meta.get('pack'):
  if meta['pack'].endswith('.gz'):x=gzip.decompress(x)
  x=x[meta['offset']:meta['offset']+meta['bytes']]
 ck(len(x)==meta['bytes'] and sha(x)==meta['sha256'],'frozen bytes')
 return x
for m in M['packs']+[x['pack'] for x in W]:
 data=(Q/m['file']).read_bytes();ck(len(data)==m['bytes']<800000 and sha(data)==m['sha256'],'native pack identity')
for f,h in L['sources'].items():ck(sha((Q/f).read_bytes())==h,'actual node archive identity')
for t in M['table'].values():raw(t)
bounds=L['bounds'];ck(sum(v['bytes']for v in M['table'].values())==bounds['tableBytes']==250120,'table bytes');ck(bounds['maxRows']==320 and bounds['inputBytes']==320*16*8 and bounds['resultBytes']==320*19*8 and bounds['scratchBytes']==21*239*8 and bounds['maxPending']==1,'storage bounds')
ck(B['url'].endswith('/Q-142/browser-test.html') and 'Chrome/156.0.0.0' in B['userAgent'] and B['animationFrames']==366,'observed public browser')
ck(len(B['cases'])==len(M['cases'])==16,'all browser cases')
counts={'flux':0,'diagnostics':0,'exactFlux':0,'exactDiagnostics':0};worst={'q130':0.,'q136':0.,'diagnostic':0.,'scaled':0.};timings=[]
def parity(p,n,k):
 ck(p['count']==n and 0<=p['exact']<=n and 0<=p['worst']<n,'browser field shape')
 ck(math.isfinite(p['maxAbs']) and 0<=p['maxScaled']<=1,'browser strict native bound')
 counts[k]+=n;counts['exact'+k.capitalize()]+=p['exact'];worst['scaled']=max(worst['scaled'],p['maxScaled'])
for b,m,n in zip(B['cases'],M['cases'],N['cases']):
 ck(b['name']==m['name']==n['name'],'browser fixture name')
 ck(b['allRepeatedMetricsIdentical'] and len(b['wallMs'])==len(b['workerMs'])==3,'three same observed parity metrics')
 ck(all(0<w<=z+1e-8 for w,z in zip(b['workerMs'],b['wallMs'])),'browser durations')
 parity(b['parity'],m['n']*19,'flux');worst[m['kind']]=max(worst[m['kind']],b['parity']['maxAbs'])
 if 'diagnostic'in m:
  parity(b['diagnostic'],m['diagnostic']['bytes']//8,'diagnostics');worst['diagnostic']=max(worst['diagnostic'],b['diagnostic']['maxAbs'])
 else:ck(b['diagnostic'] is None,'no ordinary spectral diagnostic payload')
 # Browser and Node independent engines may differ in last bits; compare same
 # frozen expected shape and both within their explicit archive tolerance.
 ck(b['parity']['count']==n['parity']['count'] and n['parity']['maxScaled']<=1,'browser/node same frozen shape')
 timings.append(dict(name=b['name'],browserWorkerMedianMs=statistics.median(b['workerMs']),browserWallMedianMs=statistics.median(b['wallMs']),priorNodeWorkerThreadMedianMs=n['medianThreadCPUms'],priorNodeWallMedianMs=n['medianWallMs']))
ck(worst['q130']<3e-12 and worst['q136']<5.4e-10 and worst['diagnostic']<1e-9,'observed absolute error bound')
ck([b['label']for b in B['guards']]==[n['label']for n in N['guards']if n['label']!='chunk'],'same 9 browser error cases')
ck(all(b['error']==n['error']for b,n in zip(B['guards'],N['guards'])),'same native malformed errors')
caseMap={x['name']:x for x in M['cases']};workerMap={x['name']:x for x in W}
for c in L['cases']:
 m=caseMap[c['name']];ck(m['kind']=='q136' and len(c['runs'])==3 and c['byteIdentical'],'actual local Q136 cases')
 a=next(x for x in workerMap[c['name']]['arrays']if x['file']==c['name']+'-js.bin');expected=sha(raw(a));ref=raw(m['output']);ck(len(ref)==bounds['resultBytes'],'output size')
 for r in c['runs']+[c['chunk1']]:
  ck(r['sha256']==expected and r['parity']['count']==m['n']*19 and r['parity']['maxScaled']<=1,'actual Node result exact existing archive')
  ck(r['workerMs']>0 and r['wallMs']>=r['workerMs'] and r['threadCPUms']>0,'worker real measured times')
 ck(c['chunk1']['sampledPeak']['arrayBuffers']>=c['chunk1']['memoryBefore']['arrayBuffers'],'measured worker memory sample')
ck(len(L['cases'])==6,'six actual local optical snapshots');ck(L['workerCounts']=={'maxLive':1,'finalLive':0},'serialized worker allocation and final teardown')
s=L['stats'];ck(s['maxPending']==1 and s['pending']==0 and s['accepted']>40 and s['stale']>=2 and s['fatal']==2 and s['aborted']==13,'bounded lifecycle outcome');ck(s['returnedBytes']==s['accepted']*bounds['resultBytes'],'only accepted result bytes counted')
ck(s['posted']==s['starts']+(s['accepted']+s['refused']+s['aborted']+s['fatal']),'all posted jobs accounted')
ck(s['transferredBytes']==s['starts']*bounds['tableBytes']+(s['posted']-s['starts'])*bounds['inputBytes'],'all input transfers accounted')
test={a['name']:a for a in L['tests']}
for k in ('one-inflight','oversize','subarray','shared','chunk-invalid'):ck(test[k]['unpostedBufferOwned'],'local rejected input retains ownership')
ck(test['worker finite refusal + recovery']['recovered'] and test['actual unexpected worker termination + recovery']['recovered'],'actual refusal/exit recovery')
ck(test['actual immediate terminate + restart + synthetic stale replay']['staleDiscarded'] and test['synthetic same-generation delayed prior id']['staleDiscarded'],'old generation and stale id rejected')
ck(test['synthetic corrupt current-id result + recovery']['recovered'] and test['synthetic stalled retirement does not allocate another worker']['failClosed'] and test['synthetic stalled retirement does not allocate another worker']['created']==1,'malformed output and hung retirement')
ck(len(L['memory'])==12 and all(a['pending']==0 and a['liveWorkers']==1 for a in L['memory']),'12 restart samples with one worker')
mem={k:{'min':min(x[k]for x in L['memory']),'max':max(x[k]for x in L['memory']),'first':L['memory'][0][k],'last':L['memory'][-1][k]}for k in ('rss','heapUsed','arrayBuffers')}
summary=dict(checks=count,observedBrowser=counts,threeRepeatFieldChecks=3*(counts['flux']+counts['diagnostics']),maxBrowserResiduals=worst,browserTiming=timings,nodeMemory=mem,nodeLifecycleChecks=L['checks'],scope='Browser result reported by unchanged Q142 published harness; Q148 improved frame/abort browser harness not run live. Local lifecycle tested actual Node Worker.')
(P/'verification.json').write_text(json.dumps(summary,indent=2)+'\n');print(count,counts,worst,mem)
