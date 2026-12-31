"""Reconstruct Q220 conditional carriers using only pre-existing archived q and no optical data/download."""
import sys,importlib.util,math,json,hashlib
from pathlib import Path
from types import SimpleNamespace
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent;S=D/'Q-220'
def loadmod(name,f):
    sp=importlib.util.spec_from_file_location(name,f);o=importlib.util.module_from_spec(sp);sys.modules[name]=o;sp.loader.exec_module(o);return o
B=loadmod('q226_frozen',D/'Q-138/kinetics.py');M=B.M;C=B.C;p=B.p;Q=B.Q
Drag=loadmod('q226_drag',D/'Q-179/model.py')
m,z,*_=C.q101.inputs();A=m.area;nc=m.n;R0=.8e-6;CO=4*math.pi/3*M.RHO
K=SimpleNamespace(M=M,p=p,R0=R0,CO=CO)
def h(a):return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def sync(q,I):
    q=q.copy();W=q[:,:,5];total=I.sum(axis=2);implicit=Q.constituent(q)[:,:,2];tol=128*np.finfo(float).eps*np.maximum(W,1e-30)
    assert np.all(abs(implicit-total)<=tol) and np.all(total<=W) and np.all(total>=0)
    q[:,:,6]=W-total;assert np.all(abs(Q.constituent(q)[:,:,2]-total)<=tol)
    return q
def mix(Y,f,sig):
    Y=Y.copy();ratio=f[:,None]/sig;shape=(len(Y),)+(1,)*(Y.ndim-2);d=ratio[:,0].reshape(shape)*Y[:,0]-ratio[:,1].reshape(shape)*Y[:,1];Y[:,0]-=d;Y[:,1]+=d
    return Y
def face(Y,F,qlocal,dt):
    don=np.where(F>=0,m.l[:,None],m.r[:,None]);j=np.arange(2)[None,:];ratio=F/qlocal[don,j,0];X=Y[don,j];flux=ratio.reshape(ratio.shape+(1,)*(Y.ndim-2))*X;Y=Y+dt*C.q84.scat(m,-flux,flux)/m.area.reshape((m.n,)+(1,)*(Y.ndim-1));return Y,flux
def geom(q):
    with B.scoped():_,g=B.geom(q,z,p)
    return g
def pressure(q):
    g=geom(q);return np.column_stack((g['Pb'],g['Pi']))
def validate(q,I,N):
    g=geom(q);T=g['T'];P=np.column_stack((g['Pb'],g['Pi']));_,fac,_,_=C.geometry_factors(g)
    r=np.where(N>0,np.cbrt(R0**3+np.divide(I,CO*N,out=np.zeros_like(I),where=N>0)),0.);v=np.zeros_like(I)
    for c,l,k in np.argwhere(I>0):
        dr=Drag.drag(float(T[c,l]),float(P[c,l]),float(r[c,l,k]));assert dr.get('domain')!='Q179 continuum extension'
        v[c,l,k]=dr['v']
    return dict(rate=v*fac[:,:,None],T=T,P=P,u=g['u'])
def unit(g,l):
    u=g['u'][:,l];hv=np.array([M.hi(t) for t in g['T'][:,l]])+.5*np.sum(u*u,axis=1);p=np.zeros((nc,8));p[:,0]=p[:,5]=1.;p[:,1:4]=u;p[:,4]=hv;return p
def load(j):
    meta=json.load(open(S/'carrier.json'))['steps'][j-1]['sample'];f=S/meta['file'];assert sha(f)==meta['sha'];f=np.load(f)
    assert all(h(f[k])==v for k,v in meta['arrays'].items());q=f['q0'];dt=float(f['record'][0]);omit=meta['omitted']
    with B.scoped():qmix,_,ff=C.vertical_mix(q,z,m,dt,1000.,C.OMEGA,p)
    I=mix(f['I0'],ff['mixMass'],q[:,:,0]);N=mix(f['N0'],ff['mixMass'],q[:,:,0]);qmix=sync(qmix,I);g=validate(qmix,I,N)
    ffra=-np.expm1(-g['rate'][:,1]*dt);F=I[:,1]*ffra;Fn=N[:,1]*ffra
    assert np.array_equal(F,f['fallCohortI']);assert h(Fn)==omit['fallCohortN']
    uf=unit(g,1);pack=uf*F.sum(axis=1)[:,None];assert h(pack)==omit['fallPacket']
    qmix[:,0]+=pack;qmix[:,1]-=pack;I[:,0]+=F;I[:,1]-=F;N[:,0]+=Fn;N[:,1]-=Fn;qmix=sync(qmix,I)
    qheat=qmix+f['rad_dq'];g=validate(qheat,I,N)
    gfra=-np.expm1(-g['rate'][:,0]*dt);G=I[:,0]*gfra;Gn=N[:,0]*gfra
    assert np.array_equal(G,f['groundCohortI']);assert h(Gn)==omit['groundCohortN']
    ug=unit(g,0);I[:,0]-=G;N[:,0]-=Gn
    assert h(I)==omit['localI'];assert h(N)==omit['localN']
    preI,fi=face(I,f['h_F'],f['localQ'],dt);preN,fn=face(N,f['h_F'],f['localQ'],dt)
    assert h(fi)==omit['faceI'];assert h(fn)==omit['faceN'];assert h(preI)==omit['preMicroI'];assert h(preN)==omit['preMicroN']
    assert np.all(f['phaseBorn']==0)
    return dict(fallFrac=ffra,groundFrac=gfra,mixMass=ff['mixMass'],q0=q,openingI=f['I0'],openingN=f['N0'],faceF=f['h_F'],localQ=f['localQ'],dt=dt,fallI=F,fallN=Fn,groundI=G,groundN=Gn,preI=preI,preN=preN,archivedQ=f['frozen'],uf=uf,ug=ug,sourceSHA=meta['sha'])
if __name__=='__main__':
    for j in range(1,5):x=load(j);print('exact',j,x['sourceSHA'],flush=True)
