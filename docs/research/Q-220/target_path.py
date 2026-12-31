"""Bounded dominant-source counterfactual, all other populations lumped by size group.
Only seed895's independent history is protected; background does not preserve original provenance.
"""
from pathlib import Path
import math,collections,importlib.util,sys
import numpy as np
P=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('q220_cohort_target',P/'cohorts.py');H=importlib.util.module_from_spec(sp);sp.loader.exec_module(H)
orig=H.X.seeds
def seed(x):
    ps=orig(x)
    for L in ps:
        for i,ls in enumerate(L):
            L[i]=[(s if s==895 else 3834+k,s,k,m,n)for s,b,k,m,n in ls]
    return ps
def lump(ps,tol=H.TOL):
    out=H.X.empty();count=0;merged=0;maxspan=0.
    for c,L in enumerate(ps):
        for l,ll in enumerate(L):
            gg=collections.defaultdict(list)
            for s,b,k,i,n in ll:gg[s,k,b if s==895 else -1].append((i,n))
            for (s,k,b),g in gg.items():
                ii,nn=map(math.fsum,zip(*g));span=max(i/n for i,n in g)/min(i/n for i,n in g)-1.;maxspan=max(maxspan,span);merged+=len(g)-1
                assert ii>0 and nn>0
                out[c][l].append((s,count,k,ii,nn));count+=1
    return out,dict(merged=merged,maxRatioSpread=maxspan,maxAreaError=None,count=count,background='one pooled group per origin-size bin; no non-target provenance')
if __name__=='__main__':
    H.X.seeds=seed;H.same_origin_group=lump;H.P=P/'target';H.P.mkdir(exist_ok=True)
    for mode in (sys.argv[1:] or ('coarse','refined','fine')):
        H.main(mode)
