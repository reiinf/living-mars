"""Bitwise test of candidates on full actual Q168 opening stage before any use."""
import cohorts as K
import sys,time,numpy as np,hashlib,json
sys.path.insert(0,str(K.D/'Q-160'));import exact as X
assert X.O is K.O
f=np.load(K.P/'broad-first.npz');m,z,*_=K.C.q101.inputs()
old=K.O.properties
try:
 K.O.properties=X.batch_original;X.fixed(1);t=time.monotonic();q,s,I,N,U,Ng,led,fr=K.run_step(*[f[k]for k in ('q0','s0','I0','N0','U0','Ng0')],z,m,f['record'],K.C.OMEGA,var=.1,bins=3,alpha=1,broad=True,reverse=False)
 vals=dict(q=q,s=s,I=I,N=N,U=U,Ng=Ng,frozen=fr,**led)
 meta=next(x for x in json.load(open(K.P/'broad.json'))['archives'] if x['name']=='broad-first.npz') if (K.P/'broad.json').exists() else None
 for k,v in vals.items():
  if k in f.files:assert np.asarray(v).tobytes()==np.asarray(f[k]).tobytes(),k
  else:assert hashlib.sha256(np.asarray(v).tobytes()).hexdigest()==meta['omitted'][k]['sha256'],k
 print('parity',len(vals),time.monotonic()-t)
 (K.P/'parity.json').write_text(json.dumps(dict(arrays=len(vals),sample='broad-first.npz',candidate='Q160 batch_original for <=100um',method='exact bitwise',wall=time.monotonic()-t))+'\n')
finally:K.O.properties=old
