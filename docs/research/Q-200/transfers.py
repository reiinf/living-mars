"""Audit actual Q192 count/mantle transport per donor and merge, reconstruct local states by exact archived hashes."""
from recover import *
def detail(name):
    mode=name.split('-')[0];r=json.load(open(D/'Q-192'/f'{mode}.json'));meta=r['steps'][0]['sample'] if name.endswith('first') else r['latestSample'];f=np.load(D/'Q-192'/meta['file']);q=f['q0'];dt=float(f['record'][0])
    with K.X.K.K.scoped():
        qmix,_,ff=K.C.vertical_mix(q,z,m,dt,1000.,K.C.OMEGA,K.p)
        I,mi=K.transport_mix(f['I0'],ff['mixMass'],q[:,:,0]);N,mn=K.transport_mix(f['N0'],ff['mixMass'],q[:,:,0]);qmix,_=K.sync(qmix,I);g=K.validate(qmix,I,N,z,True)
        fallFrac=-np.expm1(-g['rate'][:,1]*dt);frac=fallFrac;F=I[:,1]*frac;Fn=N[:,1]*frac
        assert np.array_equal(F,f['fallCohortI']);assert h(Fn)==meta['omitted']['fallCohortN']['sha256']
        mass=F.sum(axis=1);u=g['u'][:,1];H=np.zeros(len(q));active=mass>0
        H[active]=np.array([K.M.hi(t) for t in g['T'][active,1]])+.5*np.sum(u[active]*u[active],axis=1)
        pack=np.zeros((len(q),8));pack[:,0]=pack[:,5]=mass;pack[:,1:4]=mass[:,None]*u;pack[:,4]=mass*H
        assert h(pack)==meta['omitted']['fallPacket']['sha256']
        qmix[:,0]+=pack;qmix[:,1]-=pack;I[:,0]+=F;I[:,1]-=F;N[:,0]+=Fn;N[:,1]-=Fn;qmix,_=K.sync(qmix,I)
        # actual heat only changes q enthalpy: exact difference stored by original operator.
        qheat=qmix+f['rad_dq'];g=K.validate(qheat,I,N,z,True)
        groundFrac=-np.expm1(-g['rate'][:,0]*dt);frac=groundFrac;G=I[:,0]*frac;Gn=N[:,0]*frac
        assert np.array_equal(G,f['groundCohortI']);assert h(Gn)==meta['omitted']['groundCohortN']['sha256']
        I[:,0]-=G;N[:,0]-=Gn
        assert h(I)==meta['omitted']['localI']['sha256'];assert h(N)==meta['omitted']['localN']['sha256']
        endI,fi=K.transport_face(I,f['h_F'],f['localQ'],m,dt);endN,fn=K.transport_face(N,f['h_F'],f['localQ'],m,dt)
        assert h(fi)==meta['omitted']['faceI']['sha256'];assert h(fn)==meta['omitted']['faceN']['sha256']
        assert h(endI)==meta['omitted']['preMicroI']['sha256'];assert h(endN)==meta['omitted']['preMicroN']['sha256']
    return dict(localI=I,localN=N,faceI=fi,faceN=fn,mixI=mi,mixN=mn,fallI=F,fallN=Fn,groundI=G,groundN=Gn,preI=endI,preN=endN,fallFrac=fallFrac,groundFrac=groundFrac,mixMass=ff['mixMass'],q0=q,openingI=f['I0'],openingN=f['N0'],faceF=f['h_F'],localQ=f['localQ'],dt=dt)
if __name__=='__main__':
    for name in ['coarse-first','refined-first','refined-last']:
        x=detail(name);print(name,'exact',h(x['preI']),h(x['preN']))
