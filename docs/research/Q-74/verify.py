"""Independent finite phase threshold, hydro lift, accepted source debit, route checks."""
from model import *
import json,random,hashlib
rng=random.Random(74);count=0;worst={}
def ck(x):
    global count
    assert x;count+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);ck(x<=t)
# Direct independent phase enthalpy reference from Q45, not Q51 interpolator.
for j in range(120):
    T=rng.uniform(156.,309.)
    h=q51.th.phase_enthalpy(T,'ice' if T<TM else 'liquid',q51.par)
    err(float(q51.enthalpy(T)),float(h),.001,'Q45 direct enthalpy interpolation Jkg')
# 100 finite independent exact latent targets incl source-depth work.
for j in range(100):
    M=rng.uniform(.1,100);C=rng.uniform(100,30000);A=rng.uniform(.01,5);Ti=rng.uniform(260.,273.);L=rng.uniform(.001,M)
    ice=Ice(0,2.,A,M,C,Ti,0.);p=Packet(ice);a=p.state();need=M*(HI-float(q51.enthalpy(Ti)))+C*(TM-Ti)
    # Strictly insufficient heat cannot make any liquid.
    got,h=p.heat(.9*need,.9*need);ck(p.state()['liquid_kg']==0.);ck(h==0.)
    # Independent plateau root: exact thermal fusion plus hydrostatic lift.
    extra=.1*need+L*LAT+.5*G*L*L/(RHO*A)
    got,h=p.heat(extra,extra);st=p.state()
    err(st['liquid_kg'],L,1e-10,'latent mass kg');err(st['T_K'],TM,1e-10,'plateau temperature K')
    err(st['hydro_J'],.5*G*L*L/(RHO*A),1e-9,'hydro lift J')
    err(st['thermal_J']+st['hydro_J']-a['thermal_J'],.9*need+extra,1e-7,'heat balance J')
    # Actual source debit into one dry receiver, with independent total before/after.
    g=q48.Grid.rectangular(np.array([[0.]]));v=np.zeros(1);Ebefore=st['thermal_J']+st['hydro_J']+G*ice.bed_m*p.M
    r=p.release(g,v,True);after=p.state()
    err(r['debit_kg'],L,1e-10,'accepted liquid kg');err(r['carried_J'],L*HL,1e-5,'carried enthalpy J')
    Eafter=after['thermal_J']+after['hydro_J']+G*ice.bed_m*p.M+G*RHO*q48.state_energy(g,v)+r['carried_J']+r['diss_J']
    err(Eafter,Ebefore,1e-6,'released total J');err(after['ice_kg'],M-L,1e-9,'retained ice kg')
    err(p.M+v.sum()*RHO,M,1e-10,'global mass kg')
    ck(after['liquid_kg']<1e-9 and r['diss_J']>=0.)
# Blocked low donor, sealed and below threshold: no stock/enthalpy debit.
g=q48.Grid.rectangular(np.array([[0.]]));v=np.zeros(1)
for bed,threshold,enabled,status in [(-2.,0.,True,'head blocked'),(2.,0.,False,'sealed'),(2.,10.,True,'below liquid threshold')]:
    p=Packet(Ice(0,bed,1.,1.,100.,270.,threshold));p.heat(1e6,1e6);a=p.state();r=p.release(g,v,enabled)
    ck(r['status']==status and r['debit_kg']==0. and r['carried_J']==0.);ck(p.state()==a)
# Excess finite heat retained in bank at supported upper thermal limit;
# microscopic heat below representation cannot be debited without change.
p=Packet(Ice(0,2.,1.,0.,100.,270.));q,h=p.heat(1e8,1e8);err(p.state()['T_K'],310.,1e-10,'cap T K');ck(q<1e8 and h==0.)
a=p.state();q,h=p.heat(1e-20,1e-20);ck(q==0. and p.state()==a)
# Random actual Q58 face topology, thermal pulse times not aligned to route dt.
for k in range(20):
    z=np.array([[rng.uniform(0,4)for _ in range(4)]for _ in range(3)]);g=q48.Grid.rectangular(z);v=np.zeros(g.shape);j=rng.randrange(v.size)
    ice=Ice(j,float(g.z[j])+2.,.2,2.,100.,272.,.05);s=MeltRouting(g,v,ice)
    ps=[Power(.37,2.13,250000.),Power(2.37,3.83,350000.)]
    a=s.simulate(ps,1e6,duration_s=4.,thermal_dt_s=.3,route_dt_s=.07,mode='full',record=3);b=s.simulate(ps,1e6,duration_s=4.,thermal_dt_s=.3,route_dt_s=.07,mode='dynamic',record=3)
    ck(np.array_equal(a['final'],b['final']));ck(a['events']==b['events']);ck(a['steps']==b['steps'])
    ck(a['face_visits']>=b['face_visits']);ck(any(x['time_s']==.37 for x in b['events']) and any(x['time_s']==3.83 for x in b['events']))
    for r in (a,b):
        err(r['max_water_residual_kg'],0,1e-10,'small grid mass kg');err(r['max_total_residual_J'],0,1e-6,'small grid total J')
        err(r['max_thermal_residual_J'],0,1e-6,'small grid thermal J');err(r['max_mechanical_residual_J'],0,1e-6,'small grid mechanical J')
        ck(r['rows'][-1]['remaining_heat_bank_J']>=0 and np.all(r['final']>=0))
# Independent fixture byte and state checks, archive finite balances.
d=json.loads((HERE/'results.json').read_text())
for site,x in d.items():
    p=HERE.parent/'Q-52'/(site+'-reference.npz');ck(hashlib.sha256(p.read_bytes()).hexdigest()==x['input_npz_sha256'])
    p=HERE/(site+'-melt-reference.npz');ck(hashlib.sha256(p.read_bytes()).hexdigest()==x['checkpoint_sha256'])
    with np.load(p) as f:
        ck(np.array_equal(f['excess'],f['excess_full']))
        for k,r in x['cases'].items():
            ck(hashlib.sha256(f[k].astype('<f8').tobytes()).hexdigest()==r['final_sha256'])
            a=r['rows'][0];b=r['rows'][-1];err(float(f[k].sum()*RHO),b['credit_kg'],1e-9,'archive credited mass kg')
            err(a['water_kg'],b['water_kg']+float(f[k].sum()*RHO),1e-9,'archive finite mass kg')
            err(a['remaining_heat_bank_J'],b['remaining_heat_bank_J']+b['heat_delivered_J'],1e-7,'archive heat bank J')
            err(a['thermal_J']+b['heat_delivered_J'],b['thermal_J']+b['carried_liquid_enthalpy_J']+b['heat_to_source_hydro_J'],1e-6,'archive thermal J')
            err(sum(y['carried_J']for y in r['release_events']),b['carried_liquid_enthalpy_J'],1e-7,'archive carried J')
            ck(all(y['debit_kg']>=0 and y['carried_J']>0 and y['head_after_m']>=-1e-10 for y in r['release_events']))
            ck(r['max_total_residual_J']<1e-5)
        for k in ('zero','insufficient','excess_sealed'):ck(np.all(f[k]==0.))
# Input guards.
for maker in [lambda:Ice(0,0.,0.,1.,1.,270.),lambda:Ice(0,0.,1.,-1.,1.,270.),lambda:Ice(0,0.,1.,1.,1.,TM),lambda:Power(1.,0.,1.),lambda:Power(0.,1.,-1.),lambda:Packet(Ice(0,0.,1.,1.,1.,270.)).heat(-1.,1.),lambda:MeltRouting(g,np.zeros(g.shape),Ice(999,0.,1.,1.,1.,270.)),lambda:MeltRouting(g,np.zeros(g.shape),Ice(0,0.,1.,1.,1.,270.)).simulate([Power(0.,2.,1.),Power(1.,3.,1.)],1.)]:
    try:maker()
    except ValueError:ck(True)
    else:ck(False)
res=dict(assertions=count,random_phase_cases=100,random_route_grids=20,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(res)
