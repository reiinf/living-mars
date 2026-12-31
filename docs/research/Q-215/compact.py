"""Lossless compact archived SOL checkpoints, keep final checkpoint standalone."""
from pathlib import Path
import json,numpy as np,hashlib
P=Path(__file__).parent.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def compact():
 index=P/'continue-index.json';d=json.loads(index.read_text());assert d['status'] in ('complete','fail closed','bounded checkpoint');chunks=d['chunks'];todo=[c for c in chunks[:-1]if 'entryPrefix'not in c];delete=[]
 for n in range(0,len(todo),4):
  block=todo[n:n+4];arrays={}
  for c in block:
   p=P/c['file'];assert sha(p)==c['sha'];prefix=f"sol{c['sol']:02}__"
   with np.load(p,allow_pickle=False)as f:
    for k in f.files:arrays[prefix+k]=f[k].copy()
  target=P/f"sols{block[0]['sol']:02}-{block[-1]['sol']:02}.npz";np.savez_compressed(target,**arrays)
  assert target.stat().st_size<800000
  with np.load(target,allow_pickle=False)as f:
   assert set(f.files)==set(arrays)
   for k,v in arrays.items():assert np.array_equal(f[k],v),k
  for c in block:
   delete.append(P/c['file']);old=dict(file=c['file'],bytes=c['bytes'],sha=c['sha']);c.update(file=target.name,bytes=target.stat().st_size,sha=sha(target),entryPrefix=f"sol{c['sol']:02}__",originalArchive=old)
 temp=index.with_suffix('.tmp');temp.write_text(json.dumps(d,indent=2,allow_nan=False));temp.replace(index)
 for p in delete:p.unlink()
 print('compact chunks',len(chunks),'archive files',len({c['file']for c in chunks}),flush=True)
if __name__=='__main__':compact()
