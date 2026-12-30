"""Deterministic lossless IEEE float64 NPZ packing of all per-cell archives."""
from pathlib import Path
import numpy as np
import hashlib,io,zipfile,json,sys
P=Path(__file__).parent
def sha(data):return hashlib.sha256(data).hexdigest()
def pack(result,out=P/'spatial.npz'):
 arrays={}
 for i,c in enumerate(result['cases']):
  meta={}
  for k,v in c['spatial'].items():
   x=np.asarray(v,dtype='<f8')
   if not np.all(np.isfinite(x)):raise ValueError('nonfinite spatial archive')
   name=f'case{i}_{k}';arrays[name]=x
   meta[k]=dict(key=name,shape=list(x.shape),dtype=x.dtype.str,rawSha256=sha(x.tobytes(order='C')))
  c['spatial']=meta
 # npy arrays in standard zip NPZ, fixed metadata and sorted keys.
 with zipfile.ZipFile(out,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as f:
  for name in sorted(arrays):
   b=io.BytesIO();np.save(b,arrays[name],allow_pickle=False)
   z=zipfile.ZipInfo(name+'.npy',date_time=(1980,1,1,0,0,0));z.compress_type=zipfile.ZIP_DEFLATED
   f.writestr(z,b.getvalue(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
 # Independently reload each array, exact original in-memory float bits and geometry.
 with np.load(out,allow_pickle=False) as f:
  assert set(f.files)==set(arrays)
  for k,x in arrays.items():
   y=f[k];assert x.shape==y.shape and x.dtype.str==y.dtype.str and x.tobytes()==y.tobytes()
 result['codeSha256']={name:sha((P/name).read_bytes()) for name in ('model.py','run.py','pack.py','verify.py','guard.py')}
 result['spatialArchive']=dict(file=out.name,sha256=sha(out.read_bytes()),bytes=out.stat().st_size,arrays=len(arrays),uncompressedPayloadBytes=sum(x.nbytes for x in arrays.values()),exactRoundtrip=True)
 return result
if __name__=='__main__':
 result=pack(json.loads(Path(sys.argv[1]).read_text()))
 print(json.dumps(result,indent=2,allow_nan=False))
