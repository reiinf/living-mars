"""Independent actual fine banks before phase; no temporary phase group approximation."""
from pathlib import Path
import math,json,sys,importlib.util,time
import numpy as np
P=Path(__file__).resolve().parent
from carrier import K,A
def imp(name,p):
    sp=importlib.util.spec_from_file_location(name,p);x=importlib.util.module_from_spec(sp);sp.loader.exec_module(x);return x
D=P.parent;F=imp('q220_check_f',D/'Q-212/phase_fast.py')
def main():
    report=[];target='--target' in sys.argv;root=P/'target' if target else P
    for r in json.load(open(root/'fine.json')):
        st=r['step'];x=np.concatenate([np.load(root/n)['rows']for n in r['files']]);bk=np.load(root/r['bank']);q=bk['q'];p=bk['p']
        # Protected source resident region, plus selected actual significant release banks.
        a=bk['releaseMap']*A[:,None];top=np.unravel_index(a.argmax(),a.shape)
        for c,l in dict.fromkeys([(74,1)] if target else [(74,1),top]):
            e=x[(x[:,0]==c)&(x[:,1]==l)];I,N=e[:,5],e[:,6]
            t=time.process_time();b=F.bank(K.M,K,q[c,l],p[c,l],I,N,r['dt'],'DOP853',rtol=3e-10,atol=2e-12);cpu=time.process_time()-t
            err=float(np.max(abs(b['I']-e[:,7])/I));cnt=float(math.fsum(b['release'])-math.fsum(N-e[:,8]));dis=int(np.count_nonzero((b['N']>0)!=(e[:,8]>0)));dmax=float(np.max(abs(b['times']-e[:,9])))
            good=(b['N']>0)==(e[:,8]>0);same=(b['times']>=0)&(e[:,9]>=0);rt=float(np.max(abs(b['times'][same]-e[same,9]),initial=0.))
            # The full reference at this conditional bank tests phase-group approximation;
            # history-merging error from prior transport is explicitly not in this comparison.
            ids=e[:,2]==895;target_exact=bool(np.array_equal(b['N'][ids],e[ids,8]))
            a=dict(step=st,cell=int(c),layer=int(l),groups=len(e),CPU=cpu,mantleMaxRelativeInitial=err,releaseDelta=cnt,eventSupportDifferences=dis,maxMatchedEventSeconds=rt,targetExact=target_exact,allRootCoordinateDiff=dmax,exactRelease=bool(np.array_equal(b['N'],e[:,8])))
            assert target_exact and abs(cnt)<=.002*max(1.,math.fsum(b['release'])) and err<.02
            report.append(a);print(a,flush=True)
    (P/('target-phase-check.json' if target else 'fine-phase-check.json')).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
