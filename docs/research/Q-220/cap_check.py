"""Reproduce the fourth-stage route cap without mutating its accepted source checkpoint."""
from pathlib import Path
import math,json,hashlib,importlib.util
import numpy as np
P=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('q220_g',P/'cohorts.py');H=importlib.util.module_from_spec(sp);sp.loader.exec_module(H)
def main():
    j=json.load(open(P/'fine.json'));assert len(j)==3;r=j[-1];a=np.concatenate([np.load(P/n)['rows']for n in r['files']])
    ps=H.X.empty()
    for c,l,s,br,k,i,n,fi,fn,t in a:
        if fn>0:ps[int(c)][int(l)].append((int(s),int(br),int(k),float(fi),float(fn)))
    f=H.flat(ps);sha=hashlib.sha256(f.tobytes()).hexdigest();x,act,*_=H.load50(4)
    h=H.X.horizontal(x);ratio=x['mixMass'][:,None]/x['q0'][:,:,0];pred=0
    for c,L in enumerate(ps):
        for l,ll in enumerate(L):
            up=float(ratio[c,0] if l==0 else 1-ratio[c,1])
            for s,br,k,i,n in ll:
                low=1-up+up*x['fallFrac'][c,k];u=up*(1-x['fallFrac'][c,k]);lo=low*(1-x['groundFrac'][c,k])
                pred+=int(lo>0)*len(h[c,0])+int(u>0)*len(h[c,1])
    try:H.X.move(ps,x,cap=H.CAP);raise AssertionError('cap must reject')
    except ValueError as e:assert 'cap' in str(e);msg=str(e)
    assert np.array_equal(f,H.flat(ps)) and hashlib.sha256(H.flat(ps).tobytes()).hexdigest()==sha and pred>H.CAP
    out=dict(acceptedSourceStage=3,acceptedTime=24550.,rejectedStage=4,cap=H.CAP,requiredRawPaths=pred,inputPackets=len(f),sourceSHA=sha,inputBitwiseUnchanged=True,error=msg)
    (P/'cap-check.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
