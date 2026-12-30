"""Independent Q46 liquidus and Q45 saturation, finite ice+brine+gas inverse."""
from model import *
import random,hashlib,json
rng=random.Random(98);count=0;worst={}
def ck(x):
    global count
    assert x;count+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);ck(x<=t)
def raw(T,S,L,I,C,A,Vg,Md):
    v=Vg*float(q86.q51.th.psat(T,'ice'))/(RV*T);W=L+I+v
    p=q88.salt.Phases(L,S,I,0.,0.,0.);c=q88.Cell(L+I,S,C,A)
    E=c.energy(T-TM,p)+Md*CVD*(T-TM)+v*q86.uv(T)
    return W,v,E,p
# Known cold finite phase states: actual Q46 measured piecewise liquidus,
# finite vapor at actual Q45 ice pressure; direct caloric energy.
for k in range(220):
    if k<180:T=rng.uniform(TLOW+.02,TM-.02)
    else:T=TM-10**rng.uniform(-7.,-2.)
    xi=q88.salt.ice_x(T-TM);L=10**rng.uniform(-4,1);S=L*xi/(1.-xi);I=10**rng.uniform(-3,1);C=10**rng.uniform(2,5);A=10**rng.uniform(-1,3);Vg=10**rng.uniform(-2,1);Md=15000*Vg/(RD*T)
    W,v,E,p=raw(T,S,L,I,C,A,Vg,Md)
    r=phase(W,S,E,C,A,Vg,Md,v,True)
    ck(r['branch']=='cold_ice_brine_equilibrium')
    err(r['T_K'],T,1e-8,'cold inverse T K');err(r['liquid_water'],L,1e-8,'cold liquid kg');err(r['ice'],I,1e-8,'cold ice kg');err(r['vapor'],v,1e-9,'cold vapor kg');err(r['dissolved_salt'],S,1e-12,'cold salt kg')
    err(r['total_E'],E,1e-6,'cold coupled E J')
    # Primary MK Eq10 raw supercooled reference, imported common Q45 offset.
    pL=math.exp(54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T)+q86.q51.th.LIQUID_LOG_OFFSET)
    a=float(q86.q51.th.psat(T,'ice'))/pL
    err(r['aw'],a,1e-10,'independent coexist aw');err(r['pv_Pa'],float(q86.q51.th.psat(T,'ice')),1e-6,'single ice equilibrium pressure Pa')
    ck(0<r['aw']<1 and r['hh_salt']==0 and r['halite']==0)
# Strict physical unsupported states: pure cold liquid at liquidus and zero ice,
# colder than eutectic, dry salt and concentrated hydrate+solution.
for T,L,I,S in [(260.,1.,0.,q88.salt.ice_x(260.-TM)/(1-q88.salt.ice_x(260.-TM))),(270.,1.,0.,.20),(245.,.01,1.,.1),(260.,0.,0.,.1)]:
    Vg=1.;Md=15000*Vg/(RD*T);v=q86.satmass(T,Vg);C=1e5;A=1.
    try:
        # Use actual Q88 assemblage for raw state, then attempt coupled cold access.
        c=q88.Cell(L+I,S,C,A);p=c.assemblage(T-TM);E=c.energy(T-TM,p)+Md*CVD*(T-TM)+v*q86.uv(T)
        phase(L+I+v,S,E,C,A,Vg,Md,v,True)
    except Unsupported:ck(True)
    else:ck(False)
# Direct coexistence activity rejects actual noncoexistence or wrong liquidus.
for p in (q88.salt.Phases(1.,.02,0.,0.,0.,0.),q88.salt.Phases(1.,.02,1.,.001,.001,0.),q88.salt.Phases(1.,.99,1.,0.,0.,0.)):
    try:coexist_aw(260.,p)
    except Unsupported:ck(True)
    else:ck(False)
# Actual cold finite saline grids with source off, random unequal areas and
# ice-brine equilibrium, vapor exchange and signed mobile selective stocks.
for k in range(15):
    z=np.array([[rng.uniform(0,1)for _ in range(3)]for _ in range(2)]);grid=q88.q.q48.Grid.rectangular(z);W=np.ones(grid.shape)*rng.uniform(.5,2.);S=W*.01;T=260.;C=1e5;src=b.Ice(0,float(grid.z[0])+2.,1.,0.,100.,270.)
    a=Routing(grid,src,W,S,T,C,1.,15000.,rng.uniform(.05,.99),True).simulate([],0.,1.5,.5,.3,False,record=2)
    for k,v in a['max_error'].items():err(v,0.,1e-6,'random '+k)
    err(a['max_native_diss_error'],0.,1e-9,'random actual Q58 diss');ck(a['phase_calls'].get('cold_ice_brine_equilibrium',0)>0);ck(a['rows'][-1]['source_debit']==0.)
    ck(np.all(a['fields']['liquid_water']>=0)&np.all(a['fields']['ice']>=0)&np.all(a['fields']['vapor']>=0))
# Exact archived field hashes, direct cold phase + energy, actual warm/closed
# Q92 and pure Q86 regressions.
d=json.loads((HERE/'results.json').read_text())
for rel,h in d['inputs'].items():ck(hashlib.sha256((HERE.parent/rel).read_bytes()).hexdigest()==h)
for site,x in d['sites'].items():
    p=HERE/(site+'-reference.npz');ck(hashlib.sha256(p.read_bytes()).hexdigest()==x['checkpoint_SHA'])
    with np.load(p)as f:
        for name,r in x['cases'].items():
            if r['status']=='rejected':ck('field_sha'not in r);continue
            for key,sha in r['field_sha'].items():ck(hashlib.sha256(f[name+'_'+key].astype('<f8').tobytes()).hexdigest()==sha)
            t=f[name+'_t'];T=t+TM;V=f[name+'_vapor'];W=f[name+'_W'];S=f[name+'_S'];E=f[name+'_E'];A=f['area'];C=r['C_JK'];vg=r['gas_volume_m3'];Md=15000*vg/(RD*r['T_K'])
            for idx in np.ndindex(A.shape):
                wc=float(W[idx]-V[idx]);ss=float(S[idx]);c=q88.Cell(wc,ss,C,float(A[idx]));p=q88.salt.Phases(*(float(f[name+'_'+k][idx])for k in ('liquid_water','dissolved_salt','ice','hh_salt','hh_water','halite')))
                w0,s0=p.totals();err(w0+float(V[idx]),float(W[idx]),1e-9,'archive W');err(s0,ss,1e-10,'archive S')
                rawE=c.energy(float(t[idx]),p)+Md*CVD*(float(T[idx])-TM)+float(V[idx])*q86.uv(float(T[idx]));err(rawE,float(E[idx]),1e-5,'archive raw E')
                if ss>0 and r['access'] and p.ice>0:
                    a=coexist_aw(float(T[idx]),p);err(float(V[idx])*RV*float(T[idx])/vg,a*supercooled(float(T[idx])),1e-6,'archive cold p_eq')
            ck(r['max_cold_saturation_residual_Pa']<1e-6)
            a=r['rows'][0];end=r['rows'][-1];err(float(S.sum()),float(np.asarray(r['initial_S']).sum()),1e-10,'archive total S')
            err(float(W.sum())+end['source']['water_kg'],float(np.asarray(r['initial_W']).sum())+a['vapor_initial']+a['source']['water_kg'],1e-8,'archive total W')
            err(end['vapor_net'],end['vaporize']-end['deposit'],1e-9,'archive vapor balance')
        for k in ('salted_warm_regression','salted_cold_sealed_air'):ck(all(v==0. for v in x['cases'][k]['Q92_reference_L1'].values()))
        p=x['cases']['pure_cold'];err(p['Q86_liquid_L1_kg'],0.,1e-8,'actual Q86 L');err(p['Q86_ice_L1_kg'],0.,1e-8,'actual Q86 ice');err(p['Q86_vapor_L1_kg'],0.,1e-8,'actual Q86 V')
        if site=='synthetic':
            for k in ('salted_hydrate_reject','salted_single_cold_brine_reject','salted_dry_reject','salted_isolated_cold'):ck(x['cases'][k]['status']=='rejected')
            ck(x['cases']['salted_near_melt']['status']=='accepted')
res=dict(assertions=count,random_cold_phase=220,random_route_grids=15,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(res)
