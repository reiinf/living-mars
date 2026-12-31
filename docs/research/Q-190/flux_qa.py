"""Actual Q174 opening: apply original Q167 passive broadband radiation to
complete hybrid aggregate (JS direct + Q184 selection) vs Python hybrid and exact archived.
No time stepping, no new weather trajectory.
"""
from pathlib import Path
import numpy as np,json,hashlib,sys
P=Path(__file__).resolve().parent;D=P.parent;TMP=Path('/tmp/q190-direct')
sys.path.insert(0,str(D/'Q-178'));from scan import K
a=dict(np.load(D/'Q-174/exact-first.npz'));m,z,*_=K.C.q101.inputs();old=K.heat;out={}
class Done(Exception):pass
def capture(q,s,I,N,z,m,rec,omega,broad):
 _,g=K.K138.geom(q,z,K.p);out.update(q=q,s=s,I=I,N=N,T=g['T']);raise Done
K.heat=capture
try:K.run_step(*(a[k+'0']for k in ('q','s','I','N','U','Ng')),z,m,a['record'],K.C.OMEGA,var=.1,bins=3,alpha=1,broad=True,reverse=True)
except Done:pass
finally:K.heat=old
q,s,I,N,T=[out[k]for k in ('q','s','I','N','T')];keys=sorted((hashlib.sha256(q[c].tobytes()+I[c].tobytes()+N[c].tobytes()).hexdigest(),int(c))for c in np.flatnonzero(np.any(I>0,axis=(1,2))))
arc=np.load(D/'Q-174/exact-queries-00.npz');assert list(x[0]for x in keys)==list(x.decode()for x in arc['colhash'])
S=K.C.q101.q83.sun(m,a['record']);Ts,*_=K.C.ground.surface_decode(s,K.p,K.C.CS,K.C.CD);lat=np.degrees(np.arcsin(m.xyz[:,2]));alb=np.where(abs(lat)>=50,np.where(lat>0,.20,.30),.23)
ref=np.fromfile(TMP/'complete.bin',dtype='<f8')[84+84*111:].reshape(len(keys),2,37,3);js=np.fromfile(TMP/'complete-js-agg.bin',dtype='<f8').reshape(ref.shape);F=[];G=[];maxClosure=0.;maxtau=0.;maxExactTau=0.
for i,(_,c)in enumerate(keys):
 args=(float(Ts[c]),T[c],q[c]);args2=(float(S[c]),float(S[c]/a['record'][3]),float(alb[c]));f=K.L.flux_moments(*args,ref[i],*args2);g=K.L.flux_moments(*args,js[i],*args2);F.append(f);G.append(g)
 maxClosure=max(maxClosure,abs(g[:4].sum()),abs(g[4:].sum()-S[c]));maxtau=max(maxtau,float(np.max(abs(ref[i,:,0,0]-js[i,:,0,0]))));maxExactTau=max(maxExactTau,float(np.max(abs(js[i,:,0,0]-arc['tau'][i]))))
F=np.asarray(F);G=np.asarray(G);assert np.all(np.isfinite(G))and maxClosure<1e-8
d=abs(F-G);de=abs(G-arc['flux']);assert d.max()<1e-9 and de.max()<.01
np.savez_compressed(P/'flux-qa.npz',cell=np.array([c for _,c in keys]),pythonHybrid=F,jsHybrid=G,exact=arc['flux'])
r=dict(status='pass',columns=len(keys),checks=3*G.size,cohorts=int(np.count_nonzero(I>0)),maxJSPythonHybridFluxWm2=float(d.max()),maxJSArchivedExactFluxWm2=float(de.max()),maxJSPythonHybridSWDepth=maxtau,maxJSArchivedExactSWDepth=maxExactTau,maxSWLWClosureWm2=float(maxClosure),scope='original Q167/Q125 adding applied to actual frozen Q174 preheat exact/JS hybrid complete aggregate, no feedback advancement')
(P/'flux-qa.json').write_text(json.dumps(r,indent=2)+'\n');print(r)
