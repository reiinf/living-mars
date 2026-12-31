"""Lossless finite moment delta vs hybrid; immutable stage archive unchanged."""
from pathlib import Path
import numpy as np,hashlib,json
P=Path(__file__).resolve().parent
def sha(x):return hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
def compact():
 records=[]
 for f in sorted(P.glob('tailbroad-finite-rows-*.npz')):
  ff=dict(np.load(f));h=dict(np.load(P/f.name.replace('finite','hybrid')));assert np.array_equal(ff['rows'][:,:6],h['rows'][:,:6]);M=ff['mom'];H=h['mom'];idx=np.flatnonzero(np.any(M.view('u8')!=H.view('u8'),axis=(1,2)));d=P/f.name.replace('-rows-','-delta-');np.savez_compressed(d,rows=ff['rows'],idx=idx,mom=M[idx]);R=H.copy();R[idx]=M[idx];assert R.tobytes()==M.tobytes();records.append(dict(file=d.name,rowsSHA=sha(ff['rows']),momSHA=sha(M),changedRows=len(idx),originalBytes=f.stat().st_size,compressedBytes=d.stat().st_size));f.unlink()
 (P/'compact.json').write_text(json.dumps(records,indent=2)+'\n')
def load(mode):
 h=[dict(np.load(p))for p in sorted(P.glob(f'tailbroad-{mode}-rows-*.npz'))]
 if h:return h
 assert mode=='finite';out=[];records=json.load(open(P/'compact.json'))
 for e in records:
  x=dict(np.load(P/e['file']));base=np.load(P/e['file'].replace('finite-delta','hybrid-rows'))['mom'];base[x['idx']]=x['mom'];assert sha(x['rows'])==e['rowsSHA'] and sha(base)==e['momSHA'];out.append(dict(rows=x['rows'],mom=base))
 return out
if __name__=='__main__':compact()
