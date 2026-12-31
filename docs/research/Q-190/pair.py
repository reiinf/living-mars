"""Three paired native-direct vs scalar-JS actual rows (same full quad packet).
No approximation or input prep. Node startup separate; no browser/device claim."""
import numpy as np,json,sys,time,subprocess,statistics
from pathlib import Path
P=Path(__file__).resolve().parent;D=P.parent;TMP=Path('/tmp/q190-direct')
sys.path.insert(0,str(D/'Q-178'));import accelerator as A
N=json.load(open(P/'native-results.json'));ids=[1354,1444,950];rows=[next(r for r in N['rows']if r['id']==i)for i in ids];O=A.O;E=A.E
O.lib();E.lib()
def native():
 out=[]
 for r in rows:
  p=np.fromfile(TMP/f"{r['id']}.bin",dtype='<f8');n=r['nodes'];edge=p[:38].astype(int);x,n0,k,w=np.split(p[38:],4);a=np.empty((n,3));ct=time.process_time();wt=time.perf_counter();status=O.lib().q144_mie(n,x,n0,k,a)if not r['fine']else E.lib().q167_mie(n,x,n0,k,a,1);assert status==0;ex,ab,g=a.T;S=ex-ab;M=np.column_stack((ex,S,S*g));mom=np.array([w[i:j]@M[i:j]/w[i:j].sum()for i,j in zip(edge[:-1],edge[1:])]);cpu=(time.process_time()-ct)*1000;wall=(time.perf_counter()-wt)*1000;ref=np.fromfile(TMP/f"{r['id']}-mom.bin",dtype='<f8').reshape(37,3);assert mom.tobytes()==ref.tobytes()
  out.append(dict(id=r['id'],cpuMs=cpu,wallMs=wall,maxAbs=0.))
 return out
def js():
 t=time.perf_counter();p=subprocess.run(['node',str(P/'pair_node.mjs'),json.dumps([dict(id=r['id'],fine=r['fine'])for r in rows])],capture_output=True,text=True,check=True);a=json.loads(p.stdout);return a,(time.perf_counter()-t)*1000
pairs=[]
for i in range(3):
 pair={}
 for mode in ('native','js')if i%2==0 else ('js','native'):
  if mode=='native':pair[mode]=native()
  else:pair[mode],pair['nodeProcessWallMs']=js()
 print(i,[(k,sum(x['cpuMs']for x in pair[k]))for k in ('native','js')],flush=True);pairs.append(pair)
out=dict(scope='same three actual rows 1354 significant r100.885, 1444 r43.03, 950 r2.18; full 37-band kernel including recurrence and moment integration, no prep/JS startup in row timings, process wall reported separately, native extended OpenMP4 vs JS scalar, shared host',ids=ids,pairs=pairs,median={mode:{k:statistics.median(sum(x[k]for x in p[mode])for p in pairs)for k in ('cpuMs','wallMs')}for mode in ('native','js')})
(P/'paired-results.json').write_text(json.dumps(out,indent=2)+'\n');print(out['median'])
