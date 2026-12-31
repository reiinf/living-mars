"""Lossless compact archive: derive branch ID, size bin and active N from exact retained fields."""
from pathlib import Path
import numpy as np,json,hashlib
P=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def decode(p,start):
    x=np.load(p)
    if 'ids' in x:return x['ids'],x['vals']
    bank=x['bank'].astype(np.int32);seed=x['seed'].astype(np.int32);i=x['I0'];n=x['N0'];fi=x['I1'];t=x['event'];fn=np.where(t>=0.,0.,n)
    ids=np.column_stack((bank//2,bank%2,seed,np.arange(start,start+len(bank),dtype=np.int32),seed%6))
    return ids,np.column_stack((i,n,fi,fn,t))
def main():
    rp=P/'results.json';r=json.load(open(rp));old=r['files'];assert all('encoding' not in f for f in old)
    files=[];bufa=[];bufv=[];n=0;start=0;before=0
    def save(a,v):
        nonlocal start
        f=P/f'cohort4-{len(files):02d}.npz';np.savez_compressed(f,bank=(a[:,0]*2+a[:,1]).astype(np.uint16),seed=a[:,2].astype(np.uint16),I0=v[:,0],N0=v[:,1],I1=v[:,2],event=v[:,4])
        if f.stat().st_size>850000:
            f.unlink();k=len(a)//2;save(a[:k],v[:k]);save(a[k:],v[k:]);return
        aa,vv=decode(f,start);assert np.array_equal(a,aa) and np.array_equal(v,vv)
        files.append(dict(file=f.name,rows=len(a),start=start,encoding='derived-id-count-v1',sha=sha(f)));start+=len(a)
    for o in old:
        p=P/o['file'];assert sha(p)==o['sha'];a,v=decode(p,n);before+=p.stat().st_size;bufa.append(a);bufv.append(v);n+=len(a)
        if sum(map(len,bufa))>=32000:
            aa=np.concatenate(bufa);vv=np.concatenate(bufv);save(aa[:32000],vv[:32000]);bufa=[aa[32000:]];bufv=[vv[32000:]]
    if bufa and sum(map(len,bufa)):save(np.concatenate(bufa),np.concatenate(bufv))
    assert start==n==r['groups'];after=sum((P/f['file']).stat().st_size for f in files)
    r['files']=files;r['archiveCompression']=dict(beforeBytes=before,afterBytes=after,originalFiles=len(old),compactFiles=len(files),bitwiseRows=n,fieldsDerived=['origin-size bin','contiguous branch ID','remaining count exact if event negative, zero otherwise'])
    rp.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    for o in old:(P/o['file']).unlink()
    print(r['archiveCompression'])
if __name__=='__main__':main()
