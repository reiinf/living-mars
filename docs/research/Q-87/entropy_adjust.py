"""Entropy-admissible LIMITED interface adjustment, not resolved convection.
Uses Q87 common donor packet when composition itself is destabilizing;
otherwise moves only sensible heat from hotter lower to cooler upper.
Both branches neutralize same-interface density and conserve column H/species.
"""
import model as m
import numpy as np
from pathlib import Path
import json,hashlib,time
P=Path(__file__).parent
packet_adjust=m.adjust
def adjust(A,gamma,tol=2e-13):
 d=m.contrast(A,gamma);s,T,*_=m.vars(A,gamma)
 R=m.q70.RT*(A[:,:,0]+gamma*A[:,:,1])/s
 heat=(d>tol)&(R[:,0]<=R[:,1]);packet=(d>tol)&~heat
 B=A.copy();stats=dict(cells=0,packet=0.,maxfrac=0.,res=0.,interfaceGain=0.,columnMin=0.,columnLoss=0,postMax=0.,heatCells=0,heatJm2=0.)
 if np.any(heat):
  X=A[heat];ss=s[heat];rr=R[heat];tt=T[heat]
  Q=(rr[:,0]*tt[:,0]-rr[:,1]*tt[:,1])/(rr[:,0]/(m.CP*ss[:,0])+rr[:,1]/(m.CP*ss[:,1]))
  # Neutrality remains at Tl' >= Tu' because Rl <= Ru.
  Y=X.copy();Y[:,0,2]-=Q;Y[:,1,2]+=Q;B[heat]=Y
  tn=m.vars(Y,gamma)[1]
  assert np.all(Q>=0) and np.all(tn[:,0]+1e-10>=tn[:,1])
  stats['heatCells']=len(Q);stats['heatJm2']=float(Q.sum())
 if np.any(packet):
  Y,st=packet_adjust(A[packet],gamma,tol);B[packet]=Y
  stats.update(st)
 idx=heat|packet
 if np.any(idx):
  X=A[idx];Y=B[idx];di=m.entropy_interface(Y,gamma)-m.entropy_interface(X,gamma);dc=m.entropy_column(Y,gamma)-m.entropy_column(X,gamma)
  err=float(np.max(abs(X.sum(1)-Y.sum(1))/np.maximum(1,abs(X).sum(1))))
  stats.update(cells=int(idx.sum()),res=err,interfaceGain=float(di.sum()),columnMin=float(dc.min()),columnLoss=int(np.sum(dc<-1e-7)))
  if np.min(di)<-1e-7 or np.min(dc)<-1e-7 or err>2e-13:raise ValueError('entropy-admissible finite contact guard')
 post=m.contrast(B,gamma);stats['postMax']=float(post.max())
 if post.max()>tol or np.any(B[:,:,:2]<0):raise ValueError('entropy contact neutral guard')
 return B,stats

def verify():
 rng=np.random.default_rng(20261230);g=1.332;rows=[]
 for j in range(6000):
  if j<3000:
   s=10**rng.uniform(-1,3,2);x=rng.uniform(0,1,2);T=rng.uniform(90,380,2)
  else:
   tot=rng.uniform(100,300);f=rng.uniform(.04,.12);s=tot*np.array([f,1-f]);x=rng.uniform(.005,.35,2);T=rng.uniform(130,250,2)
  if j%5==0:x[j%2]=0
  if j%7==0:x[j%2]=1
  rows.append(np.stack((s*(1-x),s*x,s*m.CP*(T-m.TR)),axis=-1))
 A=np.array(rows);B,d=adjust(A,g);old=m.contrast(A,g);post=m.contrast(B,g);stable=old<=2e-13
 ee=m.entropy_column(B,g)-m.entropy_column(A,g)
 assert np.array_equal(A[stable],B[stable])
 C,d2=adjust(B,g);assert np.array_equal(C,B)
 out=dict(sourceSha=hashlib.sha256((P/'entropy_adjust.py').read_bytes()).hexdigest(),modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest(),cases=len(A),stable=int(stable.sum()),adjustStats=d,globalColumnMin=float(ee.min()),stableBitwise=True,idempotent=True,layerMassRelative=float(np.max(abs(A[:,:,:2].sum(2)-B[:,:,:2].sum(2))/A[:,:,:2].sum(2))))
 (P/'entropy-verification.json').write_text(json.dumps(out,indent=2));print(out,flush=True)

def season():
 # Actual run() operates on final finite entropy-safe callback instead of original.
 m.adjust=adjust;t=time.process_time()
 out=dict(sourceSha=hashlib.sha256((P/'entropy_adjust.py').read_bytes()).hexdigest(),modelSha=hashlib.sha256((P/'model.py').read_bytes()).hexdigest())
 try:r,data=m.run(bulk_hours=6.,mix_hours=None)
 except (RuntimeError,ValueError,FloatingPointError) as ex:
  out['run']=dict(status='fail closed',reason=str(ex),CPU=time.process_time()-t)
  (P/'entropy-season.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out,flush=True);return
 r['status']='pass';r['CPU']=time.process_time()-t;out['run']=r
 keys=('Ls','columns','capE15','globalPressurePa');arrays=dict(zip(keys,data));ix=np.arange(0,len(data[0]),10);path=P/'entropy-season-samples.npz'
 np.savez_compressed(path,index=ix,**{k:v[ix] for k,v in arrays.items()});assert path.stat().st_size<800000
 out['samples']=dict(archive=path.name,sha=hashlib.sha256(path.read_bytes()).hexdigest(),rows=len(ix),stride=10,fullArraySHA={k:hashlib.sha256(v.tobytes(order='C')).hexdigest() for k,v in arrays.items()})
 (P/'entropy-season.json').write_text(json.dumps(out,indent=2,allow_nan=False));print(out,flush=True)
 import diagnostics
 q=diagnostics.diagnostics(data,18,m.q70.forcing(18,1374));(P/'entropy-season-diagnostics.json').write_text(json.dumps(q,indent=2,allow_nan=False))
if __name__=='__main__':
 import sys
 if '--season' in sys.argv:season()
 else:verify()
