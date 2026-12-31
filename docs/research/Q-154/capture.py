"""Transcription from actual Q148 Page DOM complete report, timings ms to 0.1 precision.
No simulated samples, no inferred missing gaps. Frame/timer/longtask summaries only
as surfaced by Q148, job durations transferred individually."""
from pathlib import Path
import json
P=Path(__file__).resolve().parent
def met(a):
 if a is None:return None
 return dict(zip(('count','median','p95','max','over32','over50'),a))
zero=[0,None,None,None,0,0]
def probe(label,elapsed,frames,timer,long,wall=None,worker=None):
 d=dict(label=label,elapsed=elapsed,frames=met(frames),timerDelay=met(timer),longTasks=met(long))
 if wall is not None:d['data']=wall if worker is None else [dict(wall=w,worker=k)for w,k in zip(wall,worker)]
 return d
probes=[
probe('worker',754.5,[44,16.7,16.7,16.8,0,0],[46,.2,.7,4.9,0,0],zero,
[35.7,25.8,18.7,19.4,24.6,23,26.8,24,18.3,23,28.2,26.8,28.1,30,23,23.7,28.9,26.3,22.7,25,18.9,26.5,27,26.8],
[34.4,24.8,18.1,18.9,23.9,22,24.7,23.1,17.5,22.1,27.5,25.9,26.7,28.8,22.1,22.7,27.3,25.5,21.8,23.9,17.9,25.7,26.3,25.7]),
probe('main',1130.6,[48,16.7,50,116.7,8,3],[31,16.3,52.9,110,4,3],[4,58,64,66,4,4],
[64.3,58.4,30.4,39.4,33.5,36.4,66.2,41.1,40.6,24.7,37.1,27.9,37.1,51.5,27.7,27.7,31.7,27.9,28.2,28.1,26.7,25.9,36,33.1]),
probe('idle-baseline',760.5,[45,16.7,16.7,16.8,0,0],[46,.2,.9,9.7,0,0],zero),
probe('main',982.3,[56,16.7,16.8,33.3,2,0],[33,15.6,28.6,31.2,0,0],zero,
[32.1,29.5,24.8,24.9,30.6,30.5,41.7,28.3,25.1,27,43,36.5,32.3,26.7,26.8,30.1,27.4,28,29.7,40.7,25.1,23.7,33.8,29.8]),
probe('worker',850.2,[50,16.7,16.7,16.7,0,0],[51,.2,3.1,7.3,0,0],zero,
[34.7,27.3,23.6,23.8,39.4,37.5,43.4,37.4,24.5,27.3,27.4,26.6,27.4,29.3,26.7,24.1,27.6,30.3,27,27.3,24.2,23.2,28.7,25.6],
[32.3,26.6,23,23.2,37.9,36.7,41.7,36.5,23.7,26.4,26.6,25.7,26.7,28.6,26.1,23.6,27.1,29.6,26.1,26.4,23.1,22.3,27.5,24.8]),
probe('idle-baseline',858.5,[50,16.7,16.7,16.8,0,0],[53,.2,.3,1.3,0,0],zero),
probe('worker',668.7,[40,16.7,16.8,16.8,0,0],[41,.2,.6,3.3,0,0],zero,
[21,20.4,22.3,17.3,21.7,21.8,22.3,24.3,27.2,20.5,19.5,19.4,20.6,20.8,18.1,18.4,20.4,20,23,25.8,18.7,18.6,29.7,26],
[20.3,19.6,21.6,16.8,21.1,21.3,21.7,23.6,26.6,20,19.2,18.7,20.2,20.4,17.7,17.8,20,19.5,22.5,25.3,18.1,18.1,29.2,25.3]),
probe('main',790.9,[44,16.7,16.7,50,1,0],[31,8,21.3,57.4,1,1],[1,65,65,65,1,1],
[22.1,20.9,18.9,17.6,23.9,22.9,29.9,20.4,18.5,17.9,23.5,23.6,24.6,22.2,18.9,17.4,20.7,64.8,22.3,21.7,19.9,18.6,21.3,22.6]),
probe('idle-baseline',669,[39,16.7,16.7,16.7,0,0],[41,.2,.5,.8,0,0],zero)
]
rows=[
('seeded_cloud10800-stage0',54.3,4976,2.7921487344428897e-10,.007800174606120539,3681),
('seeded_cloud10800-stage4',36.5,4917,1.7644197214394808e-10,.006148987235124312,4887),
('seeded_clear10800-stage0',27,5037,5.0931703299283975e-11,.0007552456113388354,5397),
('seeded_clear10800-stage4',22.7,4994,5.820766091346741e-11,.000903597921692755,4656),
('seeded_cloud_sol-stage0',27.8,4987,5.384208634495734e-10,.0052117202575665,5191),
('seeded_cloud_sol-stage8',25.4,4925,4.0745362639427185e-10,.006881490063153163,4598)]
r=dict(scope='Q148 isolated actual published Q142 optical worker, foreground browser benchmark; not IX',url='https://reiinf.github.io/living-mars/docs/research/Q-148/browser-benchmark.html',title='Q148 isolated Mars optical worker lifecycle and frame test',script='./browser-benchmark.mjs',userAgent='Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/156.0.0.0 Safari/537.36',cssViewport=dict(width=1348,height=936),complete=True,bounds=dict(inputBytes=40960,maxPending=1,maxRows=320,resultBytes=48640,scratchBytes=40152,tableBytes=250120),probes=probes,stages=[dict(name=n,workerMs=t,parity=dict(count=6080,exact=e,maxAbs=a,maxScaled=s,worst=w))for n,t,e,a,s,w in rows],mainMemory=dict(jsHeapSizeLimit=4395630592,scope='main process performance.memory, not worker RSS',totalJSHeapSize=20376062,usedJSHeapSize=15650342),stats=dict(aborted=1,accepted=81,fatal=0,generation=3,maxPending=1,pending=0,posted=85,refused=1,returnedBytes=3939840,stale=0,starts=2,state='ready',transferredBytes=3899920),tests=[dict(error='worker busy or not ready',inputStillOwned=True,name='one-inflight'),dict(error='finite optical input',name='actual worker invalid then retry'),dict(error='superseded',name='actual browser terminate + restart')],evidence='Actual public foreground Q148 page rendered complete JSON; timings transcribed to 0.1ms from browser DOM report; individual raw frame gap sequences not exposed; all source fixture packs and arrays SHA-checked by executed harness.')
(P/'live-browser.json').write_text(json.dumps(r,indent=2)+'\n')
