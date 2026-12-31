"""Pin official author supplementary source and direct lab files into compact numeric arrays."""
from pathlib import Path
import hashlib,numpy as np,json
P=Path('/tmp/q144-source-cache');P.mkdir(parents=True,exist_ok=True)
IY='87086c9c03febe3043552df263930467f4f8ff880d6023e8a021370571845d43'
CL=['f8a0c7dfbf3556d22391fca768fc7681f20d9e0c322df13ee15da5c3f56c94fa','dd1f8460d7b4fff5ab6700556c973bcc51d9f90ef5395e71a7458133c8de2afe','216d75c8d84ee8922437f684d0c2d0e7ef1f092457bec075d99fee64be8132c8','fe8d5ed7d1be579b75b5859e31858c2d86f376d165a4053aea3f4609b313bced','a5521af71f54f9bc1fd3ff8e6c77e20e895decc8d5d62b0fd5b74901689b8757','f27375edc50fa2f6d20d3009d5daae01c4bea0db66993ae5352269087b5cbb09','c65350163816d0ec2758ab5db6b181498c94e5bbb4dd3e449dbcf8a10d5ec34b','f328f751bc97e021a59ae50976769584251b64224a1bf1bfb5d69cbd03707497']
def sha(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
if __name__=='__main__':
 f=Path('/tmp/q144-iy.txt');assert sha(f)==IY;A=np.loadtxt(f);assert A.shape==(2000,25) and np.all(np.diff(A[:,0])>0) and np.min(A[:,13:])>0;np.savez_compressed(P/'iy11.npz',table=A)
 C={}
 for T,h in zip(range(140,211,10),CL):
  f=Path(f'/tmp/q144-clapp-{T}.ri');assert sha(f)==h;(a:=np.loadtxt(f));C[str(T)]=a[np.argsort(a[:,0])]
 np.savez_compressed(P/'clapp95.npz',**C)
 print('sizes',[(f.name,f.stat().st_size) for f in P.glob('*.npz')])
