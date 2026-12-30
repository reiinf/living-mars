"""Independent Q74/Q51 receiving phase, finite transport/ice/energy and archives."""
from model import *
import random,hashlib,json
rng=random.Random(80);count=0;worst={}
def ck(x):
    global count
    assert x;count+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);ck(x<=t)
# Independently construct finite ice/water state and compare actual Q74 Packet inverse.
for k in range(180):
    W=rng.uniform(.001,100);C=10**rng.uniform(1,6);A=10**rng.uniform(-2,4);stage=k%3
    if stage==0:T=rng.uniform(156.,TM-.001);L=0.
    elif stage==1:T=TM;L=W*rng.random()
    else:T=rng.uniform(TM+.001,309.);L=W
    hi=float(np.interp(T,q51.TICE,q51.HICE));hl=float(np.interp(T,q51.TLIQ,q51.HLIQ))
    E=(W-L)*hi+L*hl+C*(T-TM)+.5*G*L*L/(RHO*A)
    a=phase(W,E,C,A);p=q74.Packet(q74.Ice(0,0.,A,W,C,270.));p.E=E;b=p.state()
    err(a[0],T,1e-8,'phase T');err(a[1],L,1e-9,'phase liquid');err(a[0],b['T_K'],1e-8,'Q74 T');err(a[1],b['liquid_kg'],1e-8,'Q74 liquid');err(a[3],b['hydro_J'],1e-7,'Q74 hydro')
    err(a[3]+a[4],E,1e-6,'finite local phase E')
    ck(0<=a[1]<=W)
# Controlled initial warm water downstream freezing with no melt source.
# Warm water has actual Q45 liquid enthalpy; cold substrate finite.
g=q48.Grid.rectangular(np.array([[.4,0.]]));src=q74.Ice(0,3.,1.,0.,100.,270.)
w=np.array([[2.,0.]]);T=np.array([[280.,260.]])
def run(C):
    return ThermalRouting(g,src,T,np.array([[1000.,C]]),initial_liquid=w).simulate([],0.,duration_s=60.,thermal_dt_s=10.,route_dt_s=.3)
a=run(1e5);b=run(5e3)
ck(a['ice'][0,1]>0 and a['liquid'][0,1]==0.);ck(b['ice'][0,1]>0 and b['liquid'][0,1]>0.)
ck(a['rows'][-1]['source_debit_kg']==0. and b['rows'][-1]['source_debit_kg']==0.)
# Frozen initial uphill material immobile without heat.
r=ThermalRouting(g,src,260.,1000.,initial_ice=w).simulate([],0.,duration_s=60.,thermal_dt_s=10.,route_dt_s=.3)
ck(np.array_equal(r['ice'],w));ck(np.all(r['liquid']==0));ck(r['transfers']==0)
# Preexisting mixed/ice/liquid finite random networks; no external source.
for k in range(30):
    z=np.array([[rng.uniform(0,2)for _ in range(3)]for _ in range(2)]);A=np.array([[rng.uniform(.5,3)for _ in range(3)]for _ in range(2)]);g=q48.Grid(z,A,[1.,1.4],1.2)
    T=np.array([[rng.uniform(260.,285.)for _ in range(3)]for _ in range(2)]);C=np.array([[10**rng.uniform(2,5)for _ in range(3)]for _ in range(2)])
    W=np.array([[rng.uniform(0,2.)for _ in range(3)]for _ in range(2)]);ii=np.where(T<TM,W,0.);ll=np.where(T>=TM,W,0.)
    src=q74.Ice(0,float(g.z[0])+2.,1.,0.,100.,270.);r=ThermalRouting(g,src,T,C,initial_ice=ii,initial_liquid=ll).simulate([],0.,duration_s=3.,thermal_dt_s=.37,route_dt_s=.07,record=2)
    ck(np.all(r['ice']>=0)&np.all(r['liquid']>=0));err(np.sum(r['ice']+r['liquid']),W.sum(),1e-10,'random material kg')
    err(r['max_total_residual_J'],0.,1e-6,'random combined J');err(r['max_face_diss_difference_J'],0.,1e-9,'random actual Q58 diss J')
    ck(r['rows'][-1]['source_debit_kg']==0.);ck(r['rows'][-1]['face_dissipated_J']>=-1e-10)
# Exact archives reconstruct each receiving cell caloric potential and stock.
d=json.loads((HERE/'results.json').read_text())
for site,x in d.items():
    p=HERE/(site+'-phase-reference.npz');ck(hashlib.sha256(p.read_bytes()).hexdigest()==x['checkpoint_sha256'])
    if site!='synthetic':
        p2=HERE.parent/'Q-52'/(site+'-reference.npz');ck(hashlib.sha256(p2.read_bytes()).hexdigest()==x['input_npz_sha256'])
    with np.load(p) as f:
        A=f['area'] if site!='synthetic' else np.ones(f['z'].shape)
        for k,r in x['cases'].items():
            for n,h in r['field_sha256'].items():ck(hashlib.sha256(f[k+'_'+n].astype('<f8').tobytes()).hexdigest()==h)
            L=f[k+'_liquid'];I=f[k+'_ice'];T=f[k+'_temperature'];E=f[k+'_energy'];C=np.asarray(r['recipient_capacity_JK'])
            ck(np.all(L>=0)&np.all(I>=0));ck(np.all(T>=155.-1e-9)&np.all(T<=310.+1e-9))
            raw=I*np.interp(T,q51.TICE,q51.HICE)+L*np.interp(T,q51.TLIQ,q51.HLIQ)+C*(T-TM)+.5*G*L*L/(RHO*A)
            err(float(np.max(np.abs(raw-E))),0.,1e-6,'archive cell E J');ck(np.all((I==0)|(T<=TM+1e-9)));ck(np.all((L==0)|(T>=TM-1e-9)))
            end=r['rows'][-1];err(float(L.sum()),end['grid_liquid_kg'],1e-9,'archive L kg');err(float(I.sum()),end['grid_ice_kg'],1e-9,'archive I kg')
            err(float((L+I).sum())+end['source']['water_kg'],x['ice']['mass_kg'],1e-8,'archive global W kg')
            err(r['max_face_diss_difference_J'],0.,1e-9,'archive Q58 diss J')
            ck(r['max_total_residual_J']<1e-4)
        ck(np.all(f['cold_high_liquid']==0.));ck(np.all(f['warm_ice']==0.));ck(np.all(f['sealed_liquid']+f['sealed_ice']==0.));ck(np.all(f['off_liquid']+f['off_ice']==0.))
        err(float(np.abs(f['warm_liquid']-f['no_phase_liquid']).sum()),0.,1e-8,'warm Q74 limit kg')
        ck(f['mixed_ice'].sum()>0.)
# Malformed phase/thermal input guards.
g=q48.Grid.rectangular(np.array([[0.,0.]]));src=q74.Ice(0,2.,1.,1.,100.,270.)
for fn in [lambda:phase(-1,0,1,1),lambda:phase(1,0,0,1),lambda:phase(1,float('nan'),1,1),lambda:ThermalRouting(g,src,260.,0.),lambda:ThermalRouting(g,src,260.,1.,initial_liquid=1.),lambda:ThermalRouting(g,src,280.,1.,initial_ice=1.),lambda:ThermalRouting(g,src,320.,1.),lambda:ThermalRouting(g,src,280.,1.).simulate([],0.,route_dt_s=0.),lambda:ThermalRouting(g,src,280.,1.).simulate([q74.Power(0.,2.,1.),q74.Power(1.,3.,1.)],1.)]:
    try:fn()
    except ValueError:ck(True)
    else:ck(False)
res=dict(assertions=count,random_phase_cases=180,random_route_grids=30,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(res)
