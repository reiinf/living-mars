import model as m,numpy as np,json,hashlib,math
from pathlib import Path
P=Path(__file__).parent;R=json.loads((P/'results.json').read_text());Q=json.loads((m.D/'Q-83/results.json').read_text());ld=np.longdouble;sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha((P/'model.py').read_bytes())==R['modelSha']
for k,v in R['sourceSha'].items():assert sha((m.D/k).read_bytes())==v
mesh,z,*_=m.q83.base.setup('warm',.1);a=mesh.area.astype(ld);X=mesh.xyz.astype(ld);lat=np.arcsin(X[:,2]);lon=np.arctan2(X[:,1],X[:,0]);states=[];rows=[];narrays=0
# Independent book from mass, conserved H+KE+gz sigma and absolute axial angular momentum.
def book(q,s,wall):
    J=m.p.rotation*mesh.radius**2*(1-X[:,2]**2)*(q[:,0]+s[:,0])+mesh.radius*(X[:,0]*q[:,2]-X[:,1]*q[:,1])+s[:,3]+wall
    return np.array([a@(q[:,0]-q[:,5]),a@(q[:,5]+s[:,0]),a@(q[:,4]+s[:,1]+s[:,2]+m.p.g*z*s[:,0]),a@J])
for j,c in enumerate(R['cases']):
    f=P/c['archive']['name'];assert f.stat().st_size==c['archive']['size'] and f.stat().st_size<=800000 and sha(f.read_bytes())==c['archive']['sha256']
    with np.load(f,allow_pickle=False) as ff:
        assert set(ff.files)==set(c['spatial']);v={k:ff[k] for k in ff.files}
    for k,x in v.items():assert x.dtype.str=='<f8' and list(x.shape)==c['spatial'][k]['shape'] and sha(x.tobytes())==c['spatial'][k]['sha256']
    narrays+=len(v);states.append(v);x={k:q.astype(ld) for k,q in v.items()};initial=book(x['q0'],x['s0'],np.zeros(mesh.n,dtype=ld));net=x['ASR']-x['OLR'];initial[2]+=a@net;final=book(x['q'],x['s'],x['wall']);err=float(np.max(abs(initial-final)/np.maximum(1,abs(initial))));assert err<1e-10
    I=np.zeros(mesh.n,dtype=ld);last=0.
    for h,t,Ls,S,OB in c['records']:
        assert abs(t-last-h/2)<1e-9;last+=h;de=np.arcsin(np.sin(np.deg2rad(OB))*np.sin(np.deg2rad(Ls)));I+=h*S*np.maximum(0,np.sin(lat)*np.sin(de)+np.cos(lat)*np.cos(de)*np.cos(lon+2*np.pi*t/m.q83.SOL))
    assert abs(last-c['config']['seconds'])<1e-8;solerr=float(np.max(abs(I-x['incident'])));alb=np.where(abs(np.rad2deg(np.asarray(lat,float)))>=50,np.where(lat>0,.20,.30),.23);asrerr=float(np.max(abs((1-alb)*I-x['ASR'])));raderr=float(np.max(abs(x['surface']+x['air']-net)));assert max(solerr,asrerr,raderr)<1e-6
    assert np.min(x['ASR'])>=0 and np.min(x['OLR'])>=0 and np.min(x['q'][:,5])>=0 and np.min(x['s'][:,0])>=0
    T=m.q83.q66.quantities(v['q'],m.p,z)[2];Tg=m.q83.ground.surface_decode(v['s'],m.p,m.q83.base.CS,m.q83.base.CD)[0];light=I>0;dark=~light
    rows.append(dict(method=c['method'],seconds=last,dt=c['config']['dt'],globalRel=err,solarJm2=solerr,ASRJm2=asrerr,partitionJm2=raderr,netTOAJ=float(a@net),dayGroundK=float(a[light]@Tg[light]/a[light].sum()),nightGroundK=float(a[dark]@Tg[dark]/a[dark].sum()),minAirK=float(T.min()),maxAirK=float(T.max())))
for x in states[1:]:assert np.array_equal(states[0]['q0'],x['q0']) and np.array_equal(states[0]['s0'],x['s0'])
with np.load(m.D/'Q-83/spatial.npz',allow_pickle=False) as ff:
    for k in ('q0','s0','z','support'):assert np.array_equal(states[0][k],ff[Q['cases'][1]['spatial'][k]['key']])
    assert np.array_equal(states[0]['ASR'],ff[Q['cases'][1]['spatial']['ASR']['key']]) and np.array_equal(states[0]['incident'],ff[Q['cases'][1]['spatial']['incident']['key']])
assert np.array_equal(states[1]['ASR'],states[2]['ASR']) and np.array_equal(states[1]['incident'],states[2]['incident'])
# Guard rejection tests: pressure midpoint above/below table, air temp outside, bad pressure ratio.
for Ts,Ta,pc,p in [(250,230,47700,50000),(250,230,9,10),(250,110,500,600),(250,330,500,600),(250,230,700,600)]:
    try:m.single_lw([Ts],[Ta],[pc],[p]);raise AssertionError('unsupported spectral case accepted')
    except ValueError:pass
print(json.dumps(dict(arrays=narrays,sourceHashes=len(R['sourceSha']),cases=rows,guardRejects=5,exactMatchedInitial=True,exactMatchedSW=True),indent=2,allow_nan=False))
