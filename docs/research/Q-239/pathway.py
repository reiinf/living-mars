"""Actual operator-level route accounting over every accepted substep.
No new physical path or coefficient: capture settle/surface result only.
Array axes [macrostep, phase half, band, (upper fall, ground snow, direct ground dm)].
"""
import json,sys,hashlib
from pathlib import Path
import numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-165'))
import cached as c
q=c.q129
def capture(A,U,M,h,solar,cache=True):
    oldSettle,oldSurface=q.q.settle,q.q.surface
    amounts=np.zeros((2,q.N,3)); n=[0,0]
    def settle(AA,UU,MM,C0,*args,**kw):
        ans=oldSettle(AA,UU,MM,C0,*args,**kw)
        j=n[0]; n[0]+=1
        half=j//(2*q.N);band=(j%(2*q.N))//2;layer=int(args[0]);dm=float(ans[-1]['fell'])
        assert layer in (0,1) and dm>=0 and half<2
        # The lower layer spends solid on ground; the upper layer only
        # transfers it internally. Direct operator exact finite donor closure.
        assert abs(float(ans[0][layer,2]-AA[layer,2]+dm))<1e-10
        assert abs(float(ans[2]-MM)-(dm if layer==0 else 0))<1e-9
        amounts[half,band,1 if layer==0 else 0]=dm
        return ans
    def surface(AA,UU,MM,C0,*args,**kw):
        ans=oldSurface(AA,UU,MM,C0,*args,**kw)
        j=n[1]; n[1]+=1;dm=float(ans[-1]['dm']);assert j<2*q.N
        assert abs(float(ans[2]-MM)-dm)<1e-9
        amounts[j//q.N,j%q.N,2]=dm
        return ans
    try:
        q.q.settle=settle;q.q.surface=surface
        res=c.step(A,U,M,h,solar,strict=True,conditional=True,extend=True,cache=cache)
    finally:
        q.q.settle=oldSettle;q.q.surface=oldSurface
    assert n==[4*q.N,2*q.N],n
    st=res[3];endground=res[2]
    assert np.max(abs(endground-M-amounts[:,:,1:].sum(axis=(0,2))))<1e-9
    for i,k in enumerate(('upperFall','groundSnow','surfaceDm')):
        assert abs(q.W@amounts[:,:,i].sum(0)-st[k])<1e-10
    return (*res,amounts)
def routefile(sol,amounts):
    p=P/f'route-sol{sol:02}.npz'
    tmp=p.with_suffix('.tmp.npz')
    np.savez_compressed(tmp,route=np.array(amounts))
    tmp.replace(p)
    assert p.stat().st_size<800000
    return {'file':p.name,'sha':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size}
def backfill(nsol):
    # Recover the observation-only per-band ledger on initial previously run
    # steps. All actual states/scalars exact against their archived trajectory.
    d=json.loads((P/'continue-index.json').read_text())
    for ch in d['chunks'][:nsol]:
        amounts=[]
        with np.load(P/ch['file'],allow_pickle=False) as x:
            f=ch.get('entryPrefix','');states=x[f+'states'];rec=x[f+'records'];stats=x[f+'stats']
        for i,r in enumerate(rec):
            A,U,M=q.unpack(states[i]);B,V,Z,st,*rest=capture(A,U,M,r[1],q.SOL[int(r[2])])
            assert np.array_equal(q.pack(B,V,Z),states[i+1])
            assert np.array_equal(np.array([st[k] for k in d['keys'][:-3]]+st['contacts']),stats[i])
            amounts.append(rest[-1])
        print('exact backfill',ch['sol'],len(amounts),routefile(ch['sol'],amounts),flush=True)
if __name__=='__main__':backfill(int(sys.argv[1]))
