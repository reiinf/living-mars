"""Independent controlled interface density test, including physical dry gas compositions."""
import json, hashlib
from pathlib import Path
import numpy as np
import model as m
rng=np.random.default_rng(1287)
g=1.332
# independently evaluate density from species mole inventories and ideal pressure.
S=rng.uniform(80,400,128); f=rng.uniform(.025,.25,128)
s=S[:,None]*np.column_stack((f,1-f))
x=rng.uniform(.002,.25,(128,2)); T=rng.uniform(140,315,(128,2))
A=np.stack((s*(1-x),s*x,s*m.CP*(T-m.TR)),axis=-1)
def rho(A):
    ms=A[:,:,:2].sum(axis=-1)
    tt=m.TR+A[:,:,2]/(m.CP*ms)
    pi=m.G*ms[:,1]
    nu=(A[:,:,0]+g*A[:,:,1])/ms
    return pi[:,None]/(m.q70.RT*nu*tt)
r=rho(A); B,diag=m.adjust(A,g); q=rho(B)
stable=r[:,0]>=r[:,1]
assert np.array_equal(A[stable],B[stable])
assert np.max((q[:,1]-q[:,0])/q.max(axis=-1))<3e-13
assert np.max(np.abs(B.sum(1)-A.sum(1))/np.maximum(1,np.abs(A).sum(1)))<1e-13
# Reapplication preserves all immutable stable rows including the newly neutral ones.
C,dd=m.adjust(B,g); assert np.array_equal(C,B) and dd['cells']==0
out=dict(cases=len(A),stable=int(stable.sum()),adjusted=diag['cells'],
         maxDensityInversion=float(np.max((q[:,1]-q[:,0])/q.max(axis=-1))),
         finiteStockMaxRelative=float(np.max(np.abs(B.sum(1)-A.sum(1))/np.maximum(1,np.abs(A).sum(1)))),
         idempotent=True,wholeColumnEntropyNegative=int(np.sum(m.entropy_column(B,g)-m.entropy_column(A,g)<-1e-7)),
         wholeColumnEntropyMin=float(np.min(m.entropy_column(B,g)-m.entropy_column(A,g))),
         modelSha=hashlib.sha256(Path('model.py').read_bytes()).hexdigest())
Path('root-qa.json').write_text(json.dumps(out,indent=2,allow_nan=False))
print(json.dumps(out))
