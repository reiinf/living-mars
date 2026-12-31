"""Actual near-threshold bank fail-closed and resource rejection controls."""
from pathlib import Path
import math,json,hashlib,sys,resource,importlib.util
import numpy as np
P=Path(__file__).resolve().parent
sp=importlib.util.spec_from_file_location('q232_guard_driver',P/'replay.py');R=importlib.util.module_from_spec(sp);sp.loader.exec_module(R)
def main():
    report=json.load(open(R.Q/'results.json'));bank=np.load(R.Q/'stage4-bank.npz');key=(74,1);ids,v=next((a,b)for k,a,b in R.rows(report)if k==key);q=bank['q'][key];p=float(bank['p'][key]);g,I,N=R.phase_groups(ids,v);h=R.hasharrays(ids,v,q,np.asarray(p),I,N);out=[]
    for attr,val,exc in [('MAX_GROUPS',1,ValueError),('WORKER_RSS_KIB',1,MemoryError),('MAX_STEPS',1,ValueError),('MAX_RHS',1,ValueError)]:
        old=getattr(R.B,attr);setattr(R.B,attr,val)
        try:
            try:R.B.bank(R.M,R.K,q,p,I,N,50.);raise AssertionError('missing resource rejection')
            except exc as e:
                assert 'Q232' in str(e);msg=str(e)
        finally:setattr(R.B,attr,old)
        assert h==R.hasharrays(ids,v,q,np.asarray(p),I,N)
        out.append(dict(guard=attr,limit=val,rejected=True,inputBitwiseUnchanged=True,error=msg))
    # Alter only hypothetical expected archived endpoint, not actual solver opening.
    # Protected seed895's highest-count surviving near threshold path must not be accepted as extinct.
    x=np.flatnonzero((ids[:,2]==895)&(v[:,3]>0));j=int(x[np.argmax(v[x,3])]);assert v[j,2]>0 and v[j,3]==v[j,1] and v[j,4]==-1
    bad=v.copy();bad[j,2:]=[0.,0.,50.]
    expected=next(r for r in report['phaseStats']if (r['c'],r['l'])==key)
    res=R.worker(key,ids,bad,q,p,expected)
    assert isinstance(res,dict) and res['status']=='mismatch' and res['numberDifferences']>=1 and res['rootSignDifferences']>=1
    assert h==R.hasharrays(ids,v,q,np.asarray(p),I,N)
    out.append(dict(guard='near-threshold expected release support',cell=74,layer=1,origin=895,branch=int(ids[j,3]),actualPositiveMantle=float(v[j,2]),actualActiveCount=float(v[j,3]),modifiedExpectedMantle=0.,modifiedExpectedCount=0.,rejected=True,inputBitwiseUnchanged=True,openingUnchanged=True,mismatch=res))
    (P/'guard-tests.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('PASS',len(out),'actual resource and root-support fail closed')
if __name__=='__main__':main()
