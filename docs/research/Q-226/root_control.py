"""Independent old/new dense root comparison on actual Q220 stage3 banks."""
from pathlib import Path
import math,json,time
import numpy as np
from archive import *
P=Path(__file__).resolve().parent
p=loadmod("q226_phase_audit",P/"phase_audit.py")
def main():
    r,a=p.verify.old(3);bk=np.load(p.verify.Q220/r['bank']);out=[]
    for c,l in [(267,0),(264,0),(282,0),(133,0),(74,1)]:
        v=a[(a[:,0]==c)&(a[:,1]==l)];ids=v[:,:5].astype(np.int32);vals=v[:,5:];_,I,N=p.groups(ids,vals);q=bk['q'][c,l];pp=bk['p'][c,l]
        t=time.process_time();new=p.New.bank(M,K,q,pp,I,N,50.);newCPU=time.process_time()-t;t=time.process_time();old=p.Old.bank(M,K,q,pp,I,N,50.);oldCPU=time.process_time()-t
        assert np.array_equal(new['N'],old['N']) and np.array_equal(new['I'],old['I'])
        err=float(max(abs(new['times']-old['times'])));assert err<3e-5
        row=dict(c=c,l=l,phaseVariables=len(I),released=int(np.count_nonzero(new['N']==0)),rootErrorSeconds=err,newCPU=newCPU,oldCPU=oldCPU,mantleExact=True,releasedExact=True)
        out.append(row);print(row,flush=True)
    (P/'root-control.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
