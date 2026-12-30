import hashlib,json,math
from pathlib import Path
import numpy as np
import model as m
P=Path(__file__).resolve().parent;D=P.parent
R=json.loads((P/'results.json').read_text());F=np.load(P/'spatial.npz',allow_pickle=False);ld=np.longdouble
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha((P/'spatial.npz').read_bytes())==R['archiveSha']
assert sha((P/'model.py').read_bytes())==R['modelSha']
for k,v in R['sourceSha'].items():assert sha((D/k).read_bytes())==v
assert len(F.files)==R['arrays'];allkeys=set(); rows=[]; states=[]
def book(q,s,z,xyz,radius,wall):
    g=m.p.g;O=m.p.rotation;omegaR2=O*radius**2*(1-xyz[:,2]**2)
    jrel=radius*(xyz[:,0]*q[:,2]-xyz[:,1]*q[:,1]);J=omegaR2*(q[:,0]+s[:,0])+jrel+s[:,3]+wall
    return np.column_stack((q[:,0]-q[:,5],q[:,5]+s[:,0],q[:,4]+s[:,1]+s[:,2]+g*z*s[:,0],J))
for j,c in enumerate(R['cases']):
    x={}
    for k,v in c['spatial'].items():
        a=F[v['key']];assert a.dtype.str=='<f8' and list(a.shape)==v['shape'] and sha(a.tobytes())==v['sha256'];x[k]=a;allkeys.add(v['key'])
    cfg=c['config'];mesh,z,qi,si,support,*_=m.base.setup(cfg['scenario'],cfg['wfrac']);assert np.array_equal(qi,x['q0']) and np.array_equal(si,x['s0']) and np.array_equal(z,x['z']) and np.array_equal(support,x['support'])
    A=mesh.area.astype(ld);xyz=mesh.xyz.astype(ld);lat=np.arcsin(xyz[:,2]);lon=np.arctan2(xyz[:,1],xyz[:,0]);b0=book(x['q0'].astype(ld),x['s0'].astype(ld),z.astype(ld),xyz,ld(mesh.radius),np.zeros(mesh.n,dtype=ld));b1=book(x['q'].astype(ld),x['s'].astype(ld),z.astype(ld),xyz,ld(mesh.radius),x['wall'].astype(ld));net=x['ASR'].astype(ld)-x['OLR'].astype(ld);target=A@b0;target[2]+=A@net;final=A@b1
    rel=float(np.max(abs(final-target)/np.maximum(1,abs(target))));assert rel<1e-10
    I=np.zeros(mesh.n,dtype=ld);maxorb=0.;last=0.
    for h,t,Ls,S,OB in c['records']:
        M=2*np.pi*((300+t/86400)/686.98%1);ecc=.0934;lo=0.;hi=2*np.pi
        for _ in range(70):
            mid=(lo+hi)/2
            if mid-ecc*np.sin(mid)<M:lo=mid
            else:hi=mid
        E=(lo+hi)/2;nu=np.arctan2(np.sqrt(1-ecc**2)*np.sin(E),np.cos(E)-ecc);ls=(np.rad2deg(nu)+251)%360;sn=586.2/(1-ecc*np.cos(E))**2
        maxorb=max(maxorb,abs(ls-Ls),abs(sn-S));assert OB==25.19 and abs(t-(last+h/2))<1e-9;last+=h
        decl=np.arcsin(np.sin(np.deg2rad(OB))*np.sin(np.deg2rad(Ls)));I+=h*S*np.maximum(0,np.sin(lat)*np.sin(decl)+np.cos(lat)*np.cos(decl)*np.cos(lon+2*np.pi*t/88775))
    assert abs(last-cfg['seconds'])<1e-8 and maxorb<1e-9
    sunerr=float(np.max(abs(I-x['incident'])));assert sunerr<1e-6
    alb=np.where(abs(np.rad2deg(np.asarray(lat,dtype=float)))>=50,np.where(lat>0,.20,.30),.23)
    expected=(1-alb)*I if cfg['enabled'] else np.zeros(mesh.n);asrerr=float(np.max(abs(expected-x['ASR'])));assert asrerr<1e-6
    raderr=float(np.max(abs(x['surface'].astype(ld)+x['air'].astype(ld)-net)));assert raderr<1e-6
    assert np.min(x['ASR'])>=0 and np.min(x['OLR'])>=0 and np.all(x['s'][:,0]>=0) and np.all(x['q'][:,5]>=0)
    if not cfg['enabled']:assert all(np.count_nonzero(x[k])==0 for k in ('ASR','OLR','surface','air'))
    local=None
    if not cfg['dynamics']:
        res=b1-b0;res[:,2]-=net;local=[float(v) for v in np.max(abs(res),axis=0)];assert max(abs(res[:,0]))<1e-8 and max(abs(res[:,1]))<1e-8 and max(abs(res[:,2]))<1e-5 and max(abs(res[:,3])/np.maximum(1,abs(b0[:,3])))<1e-10
        assert np.count_nonzero(x['wall'])==0 and np.count_nonzero(x['q'][:,1:4])==0
    if cfg['wfrac']==0:assert np.count_nonzero(x['q'][:,5:8])==np.count_nonzero(x['s'][:,0])==0
    q=x['q'];s=x['s'];u=q[:,1:4]/q[:,0,None];Tg=m.ground.surface_decode(s,m.p,m.base.CS,m.base.CD)[0];light=I>0;dark=~light
    rows.append(dict(config=cfg,globalRelative=rel,solarJm2=sunerr,ASRJm2=asrerr,radiationPartitionJm2=raderr,orbitResidual=maxorb,localSourceOnly=local,dayGroundMeanK=float(A[light]@Tg[light]/sum(A[light])),nightGroundMeanK=float(A[dark]@Tg[dark]/sum(A[dark])),windRMS=float(np.sqrt(A@np.sum(u*u,axis=1)/sum(A))),netTOAJ=float(A@net)))
    states.append(x)
assert allkeys==set(F.files)
for i in (1,2,3,4):assert np.array_equal(states[0]['q0'],states[i]['q0']) and np.array_equal(states[0]['s0'],states[i]['s0'])
assert np.array_equal(states[5]['q0'],states[6]['q0']) and np.array_equal(states[5]['s0'],states[6]['s0'])
print(json.dumps(dict(arrays=len(allkeys),sourceHashes=len(R['sourceSha']),cases=rows),indent=2,allow_nan=False))
