"""Fresh-process resident high-water and exact spectral node/scratch dimensions.
RSS includes interpreter, native libraries and cached publisher table: not isolated scratch."""
from pathlib import Path
import json,subprocess,sys,resource,time,math,os
P=Path(__file__).resolve().parent
def child(mode):
 import run as r
 import numpy as np
 cap,m,z=r.capture('Q-150/heldslow-last.npz')
 # Warm experimental native library and immutable grid once, same explicit
 # imported source costs separate from measured cold-coordinate radiation stage.
 if mode=='reuse':r.e.lib()
 else:r.O.lib()
 r.e.fixed(1);before=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;t=time.process_time();v=r.heat(cap,m,z,mode);cpu=time.process_time()-t;after=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
 # Bound dimensional complex scratch from actual wavelengths and indices.
 maxnodes=0;maxN=0;maxK=0;maxbase=0
 for i,j in np.argwhere(cap['I']>0):
  T=float(cap['T'][i,j]);rad=float(cap['R'][i,j]);sw,_=r.e.solar_grid(rad,1);bl=r.e.fixed(1);lam=np.concatenate([sw,*[x[0]for x in bl]])
  n,k=r.O.ri(T,lam);x=2*math.pi*rad/lam;mask=x>=.001;x=x[mask];m=np.abs((n+1j*k)[mask]*x);N=np.ceil(x+4*np.cbrt(x)+2).astype(int);K=np.maximum(N+30,np.ceil(m+30).astype(int))
  maxnodes=max(maxnodes,len(lam));maxN=max(maxN,int(N.max()));maxK=max(maxK,int(K.max()));maxbase=max(maxbase,int(np.max(16*(K+1+2*(N+1)))))
 print(json.dumps(dict(mode=mode,beforeKiB=before,afterKiB=after,stageCPU=cpu,maxSpectralNodes=maxnodes,maxMieN=maxN,maxMieK=maxK,nativeOriginalMaxArrayBytes=maxbase,nativeReuseMinimumDBytes=16*(maxK+1),fieldSHA=r.digest(v))))
if __name__=='__main__':
 if len(sys.argv)>1:child(sys.argv[1])
 else:
  rows={}
  for k in ('base','batch','reuse'):
   run=subprocess.run([sys.executable,str(P/'memory_probe.py'),k],capture_output=True,text=True,check=True)
   rows[k]=json.loads(run.stdout);print(k,rows[k]['beforeKiB'],rows[k]['afterKiB'],flush=True)
  assert rows['base']['fieldSHA']==rows['batch']['fieldSHA']==rows['reuse']['fieldSHA']
  (P/'resident-memory.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
