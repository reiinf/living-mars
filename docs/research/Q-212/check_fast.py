"""Dense-strict check on actual second-phase inputs (including 288-packet quiet bank)."""
from pathlib import Path
import math,json,sys,time
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P));import verify as v
X=v.X
fast=v.load('q212_fastcheck',P/'phase_fast.py');base=v.load('q212_terminalcheck',P/'phase.py')
def go(kind):
    r,a=v.read('refined-first',kind);x=v.Q.detail('refined-last');act=v.Q.recover('refined-last');Ps,led=X.move(v.reconstruct(a),x,cap=100000);B,pp,_=X.corrected_bank('refined-last',x,act,Ps,led)
    results=[]
    for c,l in [(71,1),(243,1),(318,1),(201,1),(240,0),(5,0)]:
        ps=Ps[c][l];I=np.array([p[3] for p in ps]);N=np.array([p[4] for p in ps]);bins=np.array([p[2] for p in ps])
        if kind=='merged':
            groups=[];ratio=I/N
            for k in range(6):
                ids=np.flatnonzero(bins==k);ids=ids[np.argsort(ratio[ids])]
                while len(ids):
                    n=np.searchsorted(ratio[ids],ratio[ids[0]]*1.002,side='right');groups.append(ids[:n]);ids=ids[n:]
            J=np.array([math.fsum(I[g]) for g in groups]);M=np.array([math.fsum(N[g]) for g in groups])
        else:J,M=I,N
        args=(X.K.M,X.K,B[c,l],pp[c,l],J,M,100.)
        t=time.process_time();f=fast.bank(*args);tf=time.process_time()-t;t=time.process_time();b=base.bank(*args);tb=time.process_time()-t
        assert np.array_equal(f['release'],b['release'])
        er=float(np.max(abs(f['I']-b['I'])/J));tr=float(np.max(abs(f['times']-b['times'])))
        assert er<3e-7 and tr<3e-5
        row=dict(kind=kind,cell=c,layer=l,variables=len(J),eventErrorSeconds=tr,mantleRelativeInitial=er,exactRelease=True,fastCPU=tf,terminalCPU=tb,fastNfev=f['nfev'],terminalNfev=b['nfev'])
        results.append(row);print(row,flush=True)
    return results
if __name__=='__main__':
    out=go('full')+go('merged');(P/'fast-verification.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
