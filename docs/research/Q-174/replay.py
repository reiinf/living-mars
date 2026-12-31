"""Fresh complete actual accepted hybrid final-stage replay; all state/source ledgers and query hashes."""
import provider as V
import numpy as np,json,hashlib
P=V.P;K=V.K;m,z,*_=K.C.q101.inputs();r=json.load(open(P/'hybrid.json'));row=r['steps'][-1];meta=r['latestSample'];f=np.load(P/meta['file']);assert hashlib.sha256((P/meta['file']).read_bytes()).hexdigest()==meta['sha256']
out,Q,T=V.run([f[k+'0']for k in V.KEYS],z,m,f['record'],row['reverse'],'hybrid',V.tab.Table());led,fr=out[6:];x=dict(zip(V.KEYS,out[:6]));x.update(frozen=fr,**led)
for k,v in x.items():
 if k in f.files:assert np.asarray(v).tobytes()==np.asarray(f[k]).tobytes(),k
 else:assert hashlib.sha256(np.ascontiguousarray(v).tobytes()).hexdigest()==meta['omitted'][k]['sha256'],k
dat,info=V.compact_records(Q);q=np.load(P/row['query']['file']);assert all(np.asarray(dat[k]).tobytes()==np.asarray(q[k]).tobytes()for k in dat)
result=dict(time=row['time'],actualOutputArrays=len(x),queryArrays=len(dat),positiveCohorts=info['positiveCohorts'],queryKinds=info['kinds'],timing=T,sourceSHA=meta['sha256'],status='all exact bitwise')
(P/'replay.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(result,flush=True)
