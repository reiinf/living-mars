"""Fresh isolated worst actual bank old retained trajectory vs bounded streaming LSODA."""
from pathlib import Path
import math,json,resource,time,sys,hashlib
import numpy as np
from archive import *
P=Path(__file__).resolve().parent
PA=loadmod('q226_mem_phaseaudit',P/'phase_audit.py');v=PA.verify
Bounded=loadmod('q226_phase_streaming',P/'phase_streaming.py')
def main(mode,c,l):
    r=json.load(open(P/'results.json'));bk=np.load(P/'stage4-bank.npz')
    ids,vals=next((a,b)for bank,a,b in v.stage_rows(r)if bank==(c,l));g,I,N=PA.groups(ids,vals);q=bk['q'][c,l];pp=bk['p'][c,l]
    before=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;cpu=time.process_time();F=Bounded if mode=='stream' else PA.New;out=F.bank(M,K,q,pp,I,N,50.);cpu=time.process_time()-cpu;peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    i,n,fi,fn,t=vals.T;fi1=np.empty_like(i);fn1=np.empty_like(n);tm=np.empty_like(n)
    for j,h in enumerate(g):
        if len(h)==1:fi1[h]=out['I'][j];fn1[h]=out['N'][j]
        else:fi1[h]=out['I'][j]*n[h]/N[j];fn1[h]=n[h] if out['N'][j]>0 else 0
        tm[h]=out['times'][j]
    assert np.array_equal(fn1,fn) and np.array_equal(fi1,fi);err=float(np.max(abs(tm-t)));assert err<3e-5
    info=dict(mode=mode,c=c,l=l,phaseVariables=len(I),nfev=out['nfev'],acceptedSteps=out.get('acceptedSteps'),retainedDenseHistories=out.get('retainedDenseHistories'),CPU=cpu,beforeRSSKiB=before,peakRSSKiB=peak,mantleExact=True,releasedExact=True,maxRootErrorSec=err,receiptSHA=hashlib.sha256(fi1.tobytes()+fn1.tobytes()).hexdigest())
    (P/f'memory-{c}-{l}-{mode}.json').write_text(json.dumps(info,indent=2,allow_nan=False)+'\n');print(info,flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
