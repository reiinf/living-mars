"""Independent actual Q45 saturation/rigid U and finite phase, actual Q80 limit."""
from model import *
import random,hashlib,json
rng=random.Random(86);count=0;worst={}
def ck(x):
    global count
    assert x;count+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);ck(x<=t)
# Compare scalar saturation and vapor U directly to imported actual Q45.
for k in range(500):
    T=rng.uniform(155.,310.);kind='ice'if T<=TM else'liquid';a=float(q51.th.psat(T,kind));err(psat(T),a,1e-10*max(1.,a),'actual Q45 saturation Pa')
    u=float(q51.th.phase_enthalpy(T,'vapour',PAR))-RV*T;err(uv(T),u,1e-8,'vapor internal U Jkg')
err(uv(TM)-HL,float(q51.th.latent(TM,'liquid',PAR))-RV*TM,1e-8,'rigid vaporization latent Jkg')
err(uv(TM)-HI,float(q51.th.latent(TM,'ice',PAR))-RV*TM,1e-8,'rigid sublimation latent Jkg')
# 240 independent constructed energies: all vapor, ice, plateau, liquid.
for k in range(240):
    stage=k%4;T=TM if stage==2 else rng.uniform(158.,TM-.01) if stage==1 else rng.uniform(TM+.01,308.) if stage==3 else rng.uniform(158.,308.)
    vg=10**rng.uniform(-1,2);Md=15000.*vg/(RD*T);C=10**rng.uniform(2,5);A=10**rng.uniform(-1,3)
    sat=vg*float(q51.th.psat(T,'ice'if T<=TM else'liquid'))/(RV*T)
    if stage==0:V=sat*rng.uniform(.01,.99);I=L=0.
    else:
        V=sat;cond=10**rng.uniform(-2,1);L=cond if stage==3 else cond*rng.uniform(.01,.99)if stage==2 else 0.;I=cond-L
    W=I+L+V;h_i=float(np.interp(T,q51.TICE,q51.HICE));h_l=float(np.interp(T,q51.TLIQ,q51.HLIQ))
    E=I*h_i+L*h_l+(C+Md*CVD)*(T-TM)+V*uv(T)+q80.hydro(L,A,G)
    tt,v,i,l,h,P,H=phase(W,E,C,A,vg,Md,V,True)
    err(tt,T,1e-8,'local T K');err(v,V,1e-9,'local vapor kg');err(i,I,1e-9,'local ice kg');err(l,L,1e-9,'local liquid kg')
    err(v+i+l,W,1e-10,'local water kg');err(H+P,E,1e-6,'local total E J')
    # Sealed vapor, independent Q80 with effective dry/vapor cv and offset.
    aa=phase(W,E,C,A,vg,Md,V,False);bb=q80.phase(W-V,E-V*UVTM,C+Md*CVD+V*CVV,A,G)
    ck(aa[1]==V);err(aa[0],bb[0],1e-10,'sealed Q80 T');err(aa[3],bb[1],1e-10,'sealed Q80 liquid');err(aa[6]+aa[5],E,1e-6,'sealed total E')
# Independent finite cold substrate / ice-only sublimation and warm condensation.
g=q48.Grid.rectangular(np.array([[1.,0.]]));src=q74.Ice(0,2.,1.,0.,100.,260.)
for T,RH,I,L in ((260.,.05,2.,0.),(280.,.05,0.,2.),(260.,1.1,0.,0.),(280.,1.1,0.,0.)):
    S=AirRouting(g,src,T,1e4,50.,15000.,RH,initial_ice=[[I,0.]],initial_liquid=[[L,0.]])
    z=S.simulate([],0.,duration_s=0.);a,b=z['rows'];err(a['grid_total_kg'],b['grid_total_kg'],1e-12,'initial finite mass kg')
    # Ground datum must not double count vaporization: fixed local total W, base
    # gravity unchanged, only hydro-depth and caloric energy rearranged.
    err(b['thermal_residual_J'],0.,1e-6,'initial thermal J');err(b['mechanical_residual_J'],0.,1e-8,'initial base PE J')
    if RH<1:ck(b['vapor_net_kg']>0 and b['min_recipient_K']<T)
    else:ck(b['vapor_net_kg']<0 and b['max_recipient_K']>T)
# Random 2×3 finite local atmospheres, initial warm/cold material, no source.
for k in range(24):
    z=np.array([[rng.uniform(0,2)for _ in range(3)]for _ in range(2)]);A=np.array([[rng.uniform(.5,3)for _ in range(3)]for _ in range(2)]);g=q48.Grid(z,A,[1.,1.4],1.2)
    T=np.array([[rng.uniform(260.,285.)for _ in range(3)]for _ in range(2)]);C=np.array([[10**rng.uniform(3,5)for _ in range(3)]for _ in range(2)])
    W=np.array([[rng.uniform(.01,2.)for _ in range(3)]for _ in range(2)]);I=np.where(T<TM,W,0.);L=np.where(T>=TM,W,0.)
    src=q74.Ice(0,float(g.z[0])+2.,1.,0.,100.,270.);r=AirRouting(g,src,T,C,5.,15000.,rng.uniform(.05,1.1),initial_ice=I,initial_liquid=L).simulate([],0.,duration_s=3.,thermal_dt_s=.37,route_dt_s=.07,record=2)
    ck(np.all(r['ice']>=0)&np.all(r['liquid']>=0)&np.all(r['vapor']>=0));err(r['max_water_residual_kg'],0,1e-9,'random material kg');err(r['max_total_residual_J'],0.,1e-6,'random combined J');err(r['max_face_diss_difference_J'],0.,1e-9,'random actual Q58 diss J')
    ck(r['rows'][-1]['source_debit_kg']==0.);err(r['rows'][-1]['max_saturated_RH_error'],0.,1e-9,'random saturated RH')
# Archives exact hashes, finite local vapor and raw caloric reconstruction.
d=json.loads((HERE/'results.json').read_text())
for site,x in d.items():
    p=HERE/(site+'-air-reference.npz');ck(hashlib.sha256(p.read_bytes()).hexdigest()==x['checkpoint_sha256'])
    if site!='synthetic':
        p2=HERE.parent/'Q-52'/(site+'-reference.npz');ck(hashlib.sha256(p2.read_bytes()).hexdigest()==x['input_npz_sha256'])
    with np.load(p)as f:
        for k,r in x['cases'].items():
            for n,h in r['field_sha256'].items():ck(hashlib.sha256(f[k+'_'+n].astype('<f8').tobytes()).hexdigest()==h)
            L=f[k+'_liquid'];I=f[k+'_ice'];V=f[k+'_vapor'];T=f[k+'_temperature'];E=f[k+'_energy']
            if 'capacity_JK'in r:
                C=np.asarray(r['capacity_JK']);T0=np.asarray(r['initial_T_K']);vg=np.asarray(r['gas_volume_m3']);Md=r['initial_dry_pressure_Pa']*vg/(RD*T0)
                A=f['area']if site!='synthetic'else np.ones(L.shape)
            else:
                C=np.ones(L.shape)*1e4;T0=np.ones(L.shape)*(280. if k=='warm_supersaturated'else 260.);vg=np.ones(L.shape)*50.;Md=15000.*vg/(RD*T0);A=np.ones(L.shape)
            ck(np.all(L>=0)&np.all(I>=0)&np.all(V>=0));ck(np.all(T>=155.-1e-9)&np.all(T<=310.+1e-9))
            raw=I*np.interp(T,q51.TICE,q51.HICE)+L*np.interp(T,q51.TLIQ,q51.HLIQ)+(C+Md*CVD)*(T-TM)+V*uv(T)+.5*G*L*L/(RHO*A)
            err(float(np.max(np.abs(raw-E))),0.,1e-5,'archive raw cell E J');ck(np.all((I==0)|(T<=TM+1e-9)));ck(np.all((L==0)|(T>=TM-1e-9)))
            a=r['rows'][0];b=r['rows'][-1]
            err(float(L.sum()),b['grid_liquid_kg'],1e-9,'archive L kg');err(float(I.sum()),b['grid_ice_kg'],1e-9,'archive I kg');err(float(V.sum()),b['grid_vapor_kg'],1e-9,'archive V kg')
            err(float((L+I+V).sum())+b['source']['water_kg'],a['grid_total_kg']+a['source']['water_kg'],1e-8,'archive global W kg')
            err(b['vapor_net_kg'],b['vaporized_kg']-b['deposited_kg'],1e-9,'archive vapor balance kg')
            err(b['vaporized_kg'],b['liquid_only_evap_kg']+b['ice_only_sublimation_kg']+b['mixed_vaporization_kg'],1e-9,'archive vapor process kg')
            err(r['max_face_diss_difference_J'],0.,1e-9,'archive Q58 diss J');ck(r['max_total_residual_J']<1e-4);err(b['max_saturated_RH_error'],0.,1e-9,'archive saturated RH')
        ck(np.array_equal(f['no_air_liquid'],f['Q80_reference_liquid']));ck(np.array_equal(f['no_air_ice'],f['Q80_reference_ice']))
        ck(np.all(f['cold_dry_liquid']==0.));ck(np.all(f['source_off_liquid']+f['source_off_ice']==0.));ck(x['cases']['air_sealed']['rows'][-1]['vapor_net_kg']==0.)
        if site=='synthetic':ck(x['cases']['ice_only_sublimation_control']['rows'][-1]['ice_only_sublimation_kg']>0.)
# malformed phase capacity and pressure guards
for fn in [lambda:phase(-1,0,1,1,1,1,0,True),lambda:phase(1,0,0,1,1,1,0,True),lambda:phase(1,0,1,1,0,1,0,True),lambda:phase(1,0,1,1,1,0,0,True),lambda:phase(1,0,1,1,1,1,2,True),lambda:phase(1,0,1,1,1,1,0,'true'),lambda:psat(100.)]:
    try:fn()
    except ValueError:ck(True)
    else:ck(False)
res=dict(assertions=count,random_phase_cases=240,random_route_grids=24,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(res)
