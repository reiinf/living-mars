"""Recover exact Q192 phase-opening mantle, number and free counts using recorded actual transfers; hashes from independent accepted run."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path(__file__).resolve().parent.parent;P=D/'Q-200'
sys.path.insert(0,str(D/'Q-192'));import provider as V
K=V.K;m,z,*_=K.C.q101.inputs()
def h(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def recover(name):
    mode=name.split('-')[0];r=json.load(open(D/'Q-192'/f'{mode}.json'));meta=r['steps'][0]['sample'] if name.endswith('first') else r['latestSample'];p=D/'Q-192'/meta['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==meta['sha256']
    f=np.load(p);q=f['q0'];dt=f['record'][0]
    with K.X.K.K.scoped():
        _,_,ff=K.C.vertical_mix(q,z,m,dt,1000.,K.C.OMEGA,K.p)
    I,_=K.transport_mix(f['I0'],ff['mixMass'],q[:,:,0]);U,_=K.transport_mix(f['U0'],ff['mixMass'],q[:,:,0])
    I[:,0]+=f['fallCohortI'];I[:,1]-=f['fallCohortI'];I[:,0]-=f['groundCohortI']
    assert h(I)==meta['omitted']['localI']['sha256']
    assert h(U)==meta['omitted']['localU']['sha256']
    I,_=K.transport_face(I,f['h_F'],f['localQ'],m,dt);U,_=K.transport_face(U,f['h_F'],f['localQ'],m,dt)
    assert np.all(f['phaseBorn']==0)
    N=f['N']+f['phaseRelease']
    for k,x in [('preMicroI',I),('preMicroN',N),('preMicroU',U)]:assert h(x)==meta['omitted'][k]['sha256'],k
    return dict(q=f['frozen'],I=I,N=N,U=U,release=f['phaseRelease'],eventTime=f['phaseEventTime'],endI=f['I'],endN=f['N'],endU=f['U'],qend=f['q'],grossSublim=f['phaseSublimGross'],grossGrow=f['phaseGrowGross'])
if __name__=='__main__':
    for name in ['coarse-first','refined-first','refined-last']:
        x=recover(name);print(name,'exact',h(x['I']),h(x['N']),h(x['U']))
