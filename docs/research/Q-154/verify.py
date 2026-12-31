"""Audit observed live Q148 DOM report, GitHub main source blobs and benchmark controls.
No fabricated raw frame gaps, no browser emulator. Individual job durations are transcribed.
"""
from pathlib import Path
import hashlib,json,math,statistics,gzip
P=Path(__file__).resolve().parent;D=P.parent;B=json.loads((P/'live-browser.json').read_text());S=json.loads((P/'github-source.json').read_text());m=json.loads((D/'Q-142/manifest.json').read_text());previous=json.loads((D/'Q-148/published-browser.json').read_text());count=0
def ck(v,k):
 global count
 assert v,k;count+=1
def sha(x):return hashlib.sha256(x).hexdigest()
for s in S:
 b=(D/s['p']).read_bytes();ck(s['match'] and not s['error'] and sha(b)==s['localSHA256'] and hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==s['sha']==s['localGitBlobSHA'] and len(b)==s['bytes'],'GitHub main exact source')
ck(len(S)==8,'all relevant source files')
# Inspect actual matched source controls, not inferred from timing.
src=(D/'Q-148/browser-benchmark.mjs').read_text();cli=(D/'Q-148/client.mjs').read_text()
controls={'same workload':"const rounds=24,selected=refs[0]" in src and src.count('refs[j%refs.length]')==2,'three alternating rounds':"for(let i=0;i<3;i++)"in src and "i===1?['main','worker']:['worker','main']"in src,'idle near worker window':"pause(Math.max(0,workerElapsed-150))"in src and "await pause(50)"in src and "await pause(100)"in src,'shared rendering and timer probe':'requestAnimationFrame(raf)'in src and "setTimeout(tick,16)"in src and "translateX("in src,'visible-only guard':"document.visibilityState!=='visible'"in src and "document.addEventListener('visibilitychange',visibility)"in src and "if(hidden||document.visibilityState!=='visible')"in src,'longtask observed':"entryTypes:['longtask']"in src and 'observer.takeRecords()'in src,'sha-gates':"await sha(b)!==pack.sha256"in src and "await sha(x)!==meta.sha256"in src,'per-job parity':src.count('check(')>=5 and "check(b.out,f.reference,f.input[15])"in src,'one worker one job':"this.#pending" in cli and "await Promise.race([this.#retired" in cli and "g!==this.#generation||!p||m?.id!==p.id" in cli,'actual canceled acceptance count gate':"c.stats().accepted!==old+1"in src,'transfer detach guard':"if(a.byteLength!==0)"in src and "transfer.some(b=>b.byteLength!==0)"in cli,'main control yields each job':"await pause(0)"in src}
for k,v in controls.items():ck(v,k)
ck(B['complete'] and B['script']=='./browser-benchmark.mjs' and B['url'].endswith('/Q-148/browser-benchmark.html') and 'Chrome/156.0.0.0' in B['userAgent'],'actual complete visible report')
ck(B['cssViewport']==dict(width=1348,height=936),'observed CSS viewport')
# Native fixtures independently verify exact packed source arrays used by live browser.
def raw(v):
 data=(D/'Q-142'/v.get('pack',v['file'])).read_bytes()
 if v.get('pack'):
  if v['pack'].endswith('.gz'):data=gzip.decompress(data)
  data=data[v['offset']:v['offset']+v['bytes']]
 ck(len(data)==v['bytes'] and sha(data)==v['sha256'],'frozen array identity');return data
refs=[c for c in m['cases']if c['kind']=='q136'];pv={c['name']:c for c in previous['cases']}
for v in m['table'].values():raw(v)
maxResidual=0;maxScaled=0
for c,b in zip(refs,B['stages']):
 ck(c['name']==b['name'] and c['n']==320 and b['workerMs']>0,'actual source snapshot name and size')
 raw(c['input']);raw(c['output']);p=b['parity'];ck(p['count']==320*19 and 0<=p['exact']<=p['count'] and 0<=p['worst']<p['count'] and 0<=p['maxScaled']<=1,'actual source tolerance')
 for k,v in p.items():ck(abs(v-pv[b['name']]['parity'][k]) <= max(1e-18,abs(v)*1e-12),'same exact Q148 previous browser metric')
 maxResidual=max(maxResidual,p['maxAbs']);maxScaled=max(maxScaled,p['maxScaled'])
ck(len(B['stages'])==len(refs)==6,'all six archived source snapshots')
orders=[('worker','main','idle-baseline'),('main','worker','idle-baseline'),('worker','main','idle-baseline')];stats={k:{'gaps':0,'over32':0,'over50':0,'longTasks':0,'timerOver32':0,'timerOver50':0,'jobs':[],'wallJobs':[],'windows':[]}for k in ('worker','main','idle-baseline')}
for j,order in enumerate(orders):
 group=B['probes'][j*3:(j+1)*3];ck(tuple(a['label']for a in group)==order,'observed alternating order')
 w=next(a for a in group if a['label']=='worker');i=group[-1];ck(abs(w['elapsed']-i['elapsed'])<10,'observed idle matched interval within 10ms')
 for p in group:
  key=p['label'];a=stats[key];elapsed=p['elapsed'];ck(elapsed>0,'positive window duration')
  for name in ('frames','timerDelay','longTasks'):
   v=p[name];ck(v is not None and 0<=v['over50']<=v['over32']<=v['count'],'consistent '+name+' counts')
   if v['count']:
    ck(all(math.isfinite(v[k]) and v[k]>=0 for k in ('median','p95','max')) and v['median']<=v['p95']<=v['max']<=elapsed,'valid '+name+' quantiles')
    ck((v['max']>32)==bool(v['over32']) and (v['max']>50)==bool(v['over50']),'threshold and maxima consistent')
   else:ck(v['median'] is None and v['p95'] is None and v['max'] is None,'empty sample null statistics')
  a['gaps']+=p['frames']['count'];a['over32']+=p['frames']['over32'];a['over50']+=p['frames']['over50'];a['longTasks']+=p['longTasks']['count'];a['timerOver32']+=p['timerDelay']['over32'];a['timerOver50']+=p['timerDelay']['over50']
  if key=='worker':
   data=p['data'];ck(len(data)==24 and all(0<x['worker']<=x['wall'] for x in data),'24 actual worker jobs')
   a['jobs']+= [x['worker']for x in data];a['wallJobs']+=[x['wall']for x in data];ck(sum(x['wall']for x in data)+150<=elapsed+5,'worker job sum inside probe window')
  elif key=='main':
   data=p['data'];ck(len(data)==24 and all(math.isfinite(x)and x>0 for x in data),'24 actual main jobs')
   a['jobs']+=data;ck(sum(data)+150<=elapsed+5,'main job sum inside probe window')
  else:ck('data'not in p,'idle no jobs')
  a['windows'].append(dict(elapsed=elapsed,frameMedian=p['frames']['median'],frameP95=p['frames']['p95'],frameMax=p['frames']['max'],timerMedian=p['timerDelay']['median'],timerP95=p['timerDelay']['p95'],timerMax=p['timerDelay']['max'],longTasks=p['longTasks']['count'],longTaskMax=p['longTasks']['max']))
ck(len(B['probes'])==9 and len(stats['worker']['jobs'])==len(stats['main']['jobs'])==72,'equal actual job counts')
for k,a in stats.items():
 a['over32fraction']=a['over32']/a['gaps'];a['over50fraction']=a['over50']/a['gaps'];a['maxFrame']=max(v['frameMax']for v in a['windows']);a['maxTimer']=max(v['timerMax']for v in a['windows']);a['maxLongTask']=max((v['longTaskMax']or 0)for v in a['windows']);a['jobCount']=len(a['jobs']);a['medianJobMs']=statistics.median(a['jobs'])if a['jobs']else None;a['medianWallJobMs']=statistics.median(a['wallJobs'])if a['wallJobs']else None
ck(stats['worker']['gaps']==134 and stats['main']['gaps']==148 and stats['idle-baseline']['gaps']==134,'observed aggregate gaps')
ck(stats['worker']['over32']==stats['worker']['over50']==stats['worker']['longTasks']==0,'worker no reported long frames/tasks')
ck(stats['main']['over32']==11 and stats['main']['over50']==3 and stats['main']['longTasks']==5,'main jank observed')
s=B['stats'];z=B['bounds'];ck(z==dict(inputBytes=320*16*8,maxPending=1,maxRows=320,resultBytes=320*19*8,scratchBytes=21*239*8,tableBytes=250120),'actual bounded payload')
ck(s['accepted']==81 and s['aborted']==s['refused']==1 and s['fatal']==s['stale']==s['pending']==0 and s['starts']==2 and s['maxPending']==1 and s['state']=='ready','actual browser lifecycle end')
ck(s['posted']==s['starts']+s['accepted']+s['refused']+s['aborted'],'all browser posts accounted')
ck(s['returnedBytes']==s['accepted']*z['resultBytes'] and s['transferredBytes']==s['starts']*z['tableBytes']+(s['posted']-s['starts'])*z['inputBytes'],'actual browser transferred bytes accounted')
ck([v['name']for v in B['tests']]==['one-inflight','actual worker invalid then retry','actual browser terminate + restart'] and B['tests'][0]['inputStillOwned'] and B['tests'][2]['error']=='superseded','real busy/invalid/abort guards')
M=B['mainMemory'];ck(0<M['usedJSHeapSize']<=M['totalJSHeapSize']<=M['jsHeapSizeLimit'] and 'not worker RSS'in M['scope'],'main heap only')
# Only summary frame metrics: aggregate counts valid, pooled p95 not computable.
for a in stats.values():a.pop('jobs');a.pop('wallJobs')
r=dict(checks=count,sourceControls=controls,maxResidual=maxResidual,maxScaled=maxScaled,probes=stats,fieldChecksFromActualBrowser=6*6080+2*72*6080,mainMemory=M,scope='Observed browser report; no mobile hardware, no raw frame sample replay; code/source controls independently inspected')
(P/'verification.json').write_text(json.dumps(r,indent=2)+'\n');print(count,stats)
