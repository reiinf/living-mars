"""Matched-clock excess-energy accounting in the receiving column.
No geographic extrapolation: one homogenized cell, Q182 pressure-coordinate gauge."""
import json,numpy as np
from experiment import old,opening,P,SOL
q=old.q;q182=old.q182
def components(Q,S,y,x):
    # Source excluded from 'total'. Surface+dry soil from actual archived
    # state; pore variable energy is sealed, same constant/lift gauge.
    whole=float(q182.book(Q,S,y,x)[2])
    soilDry=float(np.sum(S[:,2]))
    surface=float(np.sum(S[:,1]))
    pore=float(y[2])
    rest=whole-soilDry-surface-pore
    return np.array([whole,soilDry,surface,pore,rest])
def compare(label):
    with np.load(P/f'{label}.npz') as ff: a={k:ff[k] for k in ff.files}
    with np.load(P/'none.npz') as ff: b={k:ff[k] for k in ff.files}
    xa,Q,S,TD,y,T,src,meta=opening(label);xb,Qb,Sb,TDb,yb,Tb,srcb,metab=opening('none')
    init=components(Q,S,y,xa)-components(Qb,Sb,yb,xb)
    checkEpoch=meta['epoch']==metab['epoch']
    assert checkEpoch
    times,ia,ib=np.intersect1d(a['history'][:,0],b['history'][:,0],return_indices=True)
    toa=np.cumsum(a['history'][:,2],dtype=np.longdouble)
    toab=np.cumsum(b['history'][:,2],dtype=np.longdouble)
    source=np.cumsum(a['history'][:,3],dtype=np.longdouble)
    err=0.;last=None;series=[]
    for t,i,j in zip(times,ia,ib):
        ca=components(*[a['steps_'+k][i] for k in ('Q','S','y')],xa)
        cb=components(*[b['steps_'+k][j] for k in ('Q','S','y')],xb)
        extra=ca-cb
        delta=extra-init
        toaExtra=float(toa[i]-toab[j])
        residual=float(delta[0]-source[i]-toaExtra)
        err=max(err,abs(residual))
        assert abs(residual)<1e-5,(label,t,residual)
        last=dict(elapsedSols=float(t/SOL),sourceDeliveredJm2=float(source[i]),extraTOAJm2=toaExtra,changeExtraColumnJm2=float(delta[0]),openingExtraColumnJm2=float(init[0]),excessColumnJm2=extra[0],changeExtraDryJm2=float(delta[1]),changeExtraSurfaceJm2=float(delta[2]),changeExtraPoreJm2=float(delta[3]),changeExtraRemainingColumnGaugeJm2=float(delta[4]),residualJm2=residual)
        if not series or t/SOL-series[-1]['elapsedSols']>=1:
            series.append(last)
    return dict(case=label,matchedEndpoints=len(times),maxBalanceResidualJm2=err,last=last,sampled=series)
if __name__=='__main__':
    r=[compare(l) for l in ('mineral','rad','refined')]
    (P/'matched-energy.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(json.dumps([{k:v for k,v in x.items() if k!='sampled'} for x in r],indent=2))
