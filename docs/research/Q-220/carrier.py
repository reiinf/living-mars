"""Recover exact 50s pooled carrier ledger. Hash against raw recorded arrays."""
from pathlib import Path
import numpy as np,sys,json,hashlib
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-200'));import transfers as T
K=T.K;m=T.m;z=T.z;A=m.area
def h(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def load(j):
    meta=json.load(open(P/'carrier.json'))['steps'][j-1]['sample'];p=P/meta['file'];assert hashlib.sha256(p.read_bytes()).hexdigest()==meta['sha'];f=np.load(p)
    assert all(h(f[k])==v for k,v in meta['arrays'].items())
    q=f['q0'];dt=float(f['record'][0]);omit=meta['omitted']
    with K.X.K.K.scoped():
        qmix,_,ff=K.C.vertical_mix(q,z,m,dt,1000.,K.C.OMEGA,K.p)
        I,_=K.transport_mix(f['I0'],ff['mixMass'],q[:,:,0]);N,_=K.transport_mix(f['N0'],ff['mixMass'],q[:,:,0]);qmix,_=K.sync(qmix,I);g=K.validate(qmix,I,N,z,True)
        ffra=-np.expm1(-g['rate'][:,1]*dt);F=I[:,1]*ffra;Fn=N[:,1]*ffra
        assert np.array_equal(F,f['fallCohortI']);assert h(Fn)==omit['fallCohortN']
        def unit(g,l):
            u=g['u'][:,l];hv=np.array([K.M.hi(t) for t in g['T'][:,l]])+.5*np.sum(u*u,axis=1)
            p=np.zeros((m.n,8));p[:,0]=p[:,5]=1.;p[:,1:4]=u;p[:,4]=hv;return p
        uf=unit(g,1);pack=uf*F.sum(axis=1)[:,None]
        # Original inactive packet H=0; product exactly zero regardless per-unit temperature.
        assert np.array_equal(pack[:,0],F.sum(axis=1));assert h(pack)==omit['fallPacket']
        qmix[:,0]+=pack;qmix[:,1]-=pack;I[:,0]+=F;I[:,1]-=F;N[:,0]+=Fn;N[:,1]-=Fn;qmix,_=K.sync(qmix,I)
        qheat=qmix+f['rad_dq'];g=K.validate(qheat,I,N,z,True)
        gfra=-np.expm1(-g['rate'][:,0]*dt);G=I[:,0]*gfra;Gn=N[:,0]*gfra
        assert np.array_equal(G,f['groundCohortI']);assert h(Gn)==omit['groundCohortN']
        ug=unit(g,0);I[:,0]-=G;N[:,0]-=Gn
        assert h(I)==omit['localI'];assert h(N)==omit['localN']
        preI,fi=K.transport_face(I,f['h_F'],f['localQ'],m,dt);preN,fn=K.transport_face(N,f['h_F'],f['localQ'],m,dt)
        assert h(fi)==omit['faceI'];assert h(fn)==omit['faceN'];assert h(preI)==omit['preMicroI'];assert h(preN)==omit['preMicroN']
    assert np.all(f['phaseBorn']==0), 'new activation unsupported'
    x=dict(fallFrac=ffra,groundFrac=gfra,mixMass=ff['mixMass'],q0=q,openingI=f['I0'],openingN=f['N0'],faceF=f['h_F'],localQ=f['localQ'],dt=dt,fallI=F,fallN=Fn,groundI=G,groundN=Gn,preI=preI,preN=preN)
    act=dict(q=f['frozen'],release=f['phaseRelease'])
    return x,act,uf,ug,f
