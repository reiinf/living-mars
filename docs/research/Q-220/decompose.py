"""Exact published Q212 per-bank/per-origin residual decomposition, no physical solver."""
from pathlib import Path
import numpy as np, math,json
P=Path(__file__).resolve().parent
D=P.parent/'Q-212'
def read(n):
    j=json.load(open(D/f'lsoda-full-{n}.json'));a=np.concatenate([np.load(D/f)['rows']for f in j['files']])
    return j,a
def main():
    # m.area from actual mesh, use immutable Q192 solver mesh.
    import sys
    sys.path.insert(0,str(P.parent/'Q-200'));import transfers as T
    A=T.m.area
    out=[]
    s=[read(x)for x in ('coarse-first','refined-first','refined-last')]
    def acc(a,mode):
        if mode=='bank':ix=2*a[:,0].astype(int)+a[:,1].astype(int);n=640
        else:ix=a[:,2].astype(int);n=3840
        return np.bincount(ix,weights=(a[:,6]-a[:,8])*A[a[:,0].astype(int)],minlength=n)
    for mode in ('bank','origin'):
        c,r1,r2=[acc(a,mode) for _,a in s];r=r1+r2;dd=r-c
        xx=np.argsort(abs(dd))[::-1];top=xx[:16]
        pos=math.fsum(dd[dd>0]);neg=math.fsum(dd[dd<0])
        out.append(dict(mode=mode,coarse=math.fsum(c),refined=math.fsum(r),delta=math.fsum(dd),positive=pos,negative=neg,absoluteMapL1=math.fsum(abs(dd)),top=[dict(index=int(i),cell=int(i)//(2 if mode=='bank' else 12),layer=(int(i)%2 if mode=='bank' else int(i)//6%2),bin=None if mode=='bank' else int(i)%6,coarse=float(c[i]),refinedFirst=float(r1[i]),refinedSecond=float(r2[i]),delta=float(dd[i]))for i in top],top4FractionAbsolute=float(abs(dd[xx[:4]]).sum()/abs(dd).sum())))
        print(mode,'agg',math.fsum(dd),'pos',pos,'neg',neg,'top',out[-1]['top'][:5],flush=True)
    (P/'decomposition.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
