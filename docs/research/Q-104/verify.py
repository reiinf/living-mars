"""Independent numerical checks of Akinfiev source rows, MK pressure,
finite stock and energy ledger; heldout randomized exact liquid states."""
from model import *
import random,json,hashlib
HERE=Path(__file__).resolve().parent
rgen=random.Random(104315);count=0;worst={}
def ck(x):
    global count
    assert x;count+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);assert x<=t,(name,x,t,a,b);ck(True)
def raw_aw(T,m):
    w=(T-263.15)/5.;fit=([.3709,.03218,.2240,.003825],[.3737,.04164,.2366,.003135],[.3764,.04957,.2465,.002567]);i=min(1,math.floor(w));f=w-i
    A,B,G,C=[fit[i][k]*(1-f)+fit[i+1][k]*f for k in range(4)]
    sq=math.sqrt(m);phi=1.-A/(1.2+1/sq)+m*(B+G*math.exp(-2.*sq))+2.*C*m*m
    return math.exp(-2.*m*phi/55.50837)
def raw_pl(T):
    l=54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T)
    return math.exp(l+q86.q51.th.LIQUID_LOG_OFFSET)
def raw_pi(T):return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def raw_E(T,w,s,v,C,A,Md):
    d=T-TM;p=.5*g*(w+s)**2/(rho*A)
    return w*(q88.HL+q88.CW*d)+s*q88.CS*d+C*d+p+Md*CVD*d+v*(UVTM+CVV*d)
def make(T,m,w,C,A,Vg,pdry):
    s=m*MW*w;a=raw_aw(T,m);p=a*raw_pl(T);v=p*Vg/(RV*T);Md=pdry*Vg/(RD*T);E=raw_E(T,w,s,v,C,A,Md)
    return dict(W=w+v,S=s,E=E,C=C,A=A,Vg=Vg,Md=Md,oldv=v,access=True),v,p,E

# Heldout exact equilibria: finite 0.003–10kg liquid, variable gas/heat/area,
# thermal and compositional roots not training points. Sample strictly stable
# states using separate formulas and actual inherited phase diagram.
for i in range(160):
    T=rgen.uniform(TMIN+.01,TMAX-.01);mi=brentq(lambda m:raw_aw(T,m)*raw_pl(T)-raw_pi(T),.000001,3.);xi=q88.salt.ice_x(T-TM);mi=max(mi,xi/(1.-xi)/MW)
    m=rgen.uniform(mi+.001,2.999);w=10**rgen.uniform(-2.5,1.);C=10**rgen.uniform(2,5);A=10**rgen.uniform(-2,3);Vg=w*10**rgen.uniform(-1,1.5);pdry=10**rgen.uniform(2.5,4.7)
    a,v,p,E=make(T,m,w,C,A,Vg,pdry);r=phase(**a)
    ck(r['branch']=='cold_single_brine_Q50');ck(r['ice']==r['hh_salt']==r['halite']==0);ck(r['chemical']['phase_ok'])
    err(r['T_K'],T,1e-8,'T_K');err(r['liquid_water'],w,1e-9,'W_kg');err(r['vapor'],v,1e-10,'vap_kg');err(r['dissolved_salt'],a['S'],1e-12,'S_kg');err(r['aw'],raw_aw(T,m),1e-10,'aw');err(r['pv_Pa'],p,1e-6,'pv_Pa');err(r['total_E'],E,2e-6,'E_J');ck(r['pv_Pa']<raw_pi(T))

# Boundary-disagreement guards: direct all-liquid solver must reject both
# sides where Q46 liquidus and chemical potential signs differ; no override.
for T in (264.15,268.15,269.15,271.15):
    mi=brentq(lambda m:raw_aw(T,m)*raw_pl(T)-raw_pi(T),.000001,3.);xi=q88.salt.ice_x(T-TM);m=.5*(mi+xi/(1-xi)/MW);a,*_=make(T,m,1.,1.e5,1.,4.,15000.)
    try:cold_single(*(a[k]for k in ('W','S','E','C','A','Vg','Md')),0.,-1800.,130.)
    except Unsupported as exc:ck('chemical potential' in str(exc))
    else:ck(False)


# Explicit access/validation parity; no inaccessible branch can create vapor.
for access,Vg,Md,oldv in ((False,4.,1.,.03),(False,0.,0.,0.),(False,0.,0.,.03),(True,0.,0.,0.),(True,4.,1.,-.01),(True,4.,1.,2.),(1,4.,1.,.03)):
    x,v,p,E=make(268.,2.,1.,1.e5,1.,4.,15000.);x.update(access=access,Vg=Vg,Md=Md,oldv=oldv)
    # New branch must match the inherited result/error for invalid oldv/access
    # or sealed/no-geometry, regardless of energy or candidate concentration.
    try:old=base_phase(**x)
    except ValueError as ex:
        try:phase(**x)
        except ValueError as ey:ck(type(ex)==type(ey) and str(ex)==str(ey))
        else:ck(False)
    else:
        now=phase(**x);ck(old==now);ck(now['vapor']==oldv)

D=json.loads((HERE/'results.json').read_text());h=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for p,x in D['inputs'].items():ck(h(P/p)==x)
ck(h(HERE/'domain.npz')==D['domain']['sha256']);ck(h(HERE/'route.npz')==D['route']['sha256'])
with np.load(HERE/'domain.npz')as f:
    a=f['domain'];th=f['thresholds'];ck(a.shape==(201,119,7));ck(len(th)==201)
    for i,j in [(0,0),(200,118),(60,44),(101,100),(154,0),*( (rgen.randrange(201),rgen.randrange(119))for _ in range(400))]:
        T,m,aw0,dx,mu,x,y=a[i,j];err(aw0,raw_aw(T,m),2e-15,'domain_aw');err(mu,math.log(raw_aw(T,m)*raw_pl(T)/raw_pi(T)),3e-15,'domain_mu');ck((dx>0)==bool(x));ck((mu<0)==bool(y))
    counts=D['domain']['counts'];x=a[:,:,5].astype(bool);y=a[:,:,6].astype(bool);ck(int(np.sum(x&y))==counts['both_liquid']);ck(int(np.sum(~x&~y))==counts['both_ice']);ck(int(np.sum(x&~y))==counts['Q46_liquid_Q50_ice']);ck(int(np.sum(~x&y))==counts['Q46_ice_Q50_liquid']);ck(sum(counts.values())==a.shape[0]*a.shape[1])
for row in D['domain']['Archer_Table9_overlap']:
    aa=math.exp(-2*row['molality']*row['Archer_phi']/55.50837);err(row['Archer_aw'],aa,1e-14,'Archer table aw');err(row['Q50_aw'],raw_aw(row['T_K'],row['molality']),1e-14,'Archer Q50');ck(abs(row['relative_error'])<.01)
for row in D['domain']['Archer_Table5_mineral_bounds']:ck(row['molality']>3.);ck(row['wt_fraction']>3*MW/(1+3*MW))
for n,r in D['local'].items():
    x=r['inputs'];old=r['Q98'];new=r['Q104']
    if n in ('dry','wet'):ck(old['status']=='rejected'and new['status']=='accepted');ck(new['state']['branch']=='cold_single_brine_Q50');ck((new['net_vapor']>0)==(n=='dry'))
    elif n in ('sealed_dry','warm_Q92','mixed_Q98'):ck(old==new)
    else:ck(old['status']==new['status']=='rejected');continue
    st=new['state'];err(st['liquid_water']+st['ice']+st['hh_water']+st['vapor'],x['W'],1e-9,'local W');err(st['dissolved_salt']+st['hh_salt']+st['halite'],x['S'],1e-10,'local S');err(st['total_E'],x['E'],1e-6,'local E');
    if st['branch']=='cold_single_brine_Q50':
        err(raw_E(st['T_K'],st['liquid_water'],x['S'],st['vapor'],x['C'],x['A'],x['Md']),x['E'],1e-6,'local raw E');err(st['pv_Pa'],raw_aw(st['T_K'],st['chemical']['molality'])*raw_pl(st['T_K']),1e-6,'local raw pv')
route=D['route'];meta=route['parameters'];ck(route['controls']['dry']['status']=='rejected');ck(all(v==0 for v in route['controls']['sealed']['L1'].values()))
with np.load(HERE/'route.npz') as f:
    for n,r in route['cases'].items():
        ck(r['status']=='accepted');ev=r['rows'][-1];a=r['rows'][0];
        for k,hh in r['field_sha'].items():ck(hashlib.sha256(f[n+'_'+k].astype('<f8').tobytes()).hexdigest()==hh)
        V=f[n+'_vapor'];T=f[n+'_t']+TM;S=f[n+'_S'];W=f[n+'_W'];E=f[n+'_E'];L=f[n+'_liquid_water'];I=f[n+'_ice'];Md=meta['pdry']*meta['Vg']/(RD*meta['initial_T_K']);
        ck(np.all(I>=0));ck(n=='source_on' or np.all(I==0));err(S.sum(),f['S_initial'].sum(),1e-12,'route S');err(W.sum()+ev['source']['water_kg'],f['W_initial'].sum()+a['vapor_initial']+a['source']['water_kg'],1e-9,'route W')
        err(ev['vapor_net'],ev['vaporize']-ev['deposit'],1e-10,'route V');err(ev['vapor_net'],float(V.sum())-a['vapor_initial'],1e-10,'route final V')
        for ix in np.ndindex(V.shape):
            err(W[ix],L[ix]+V[ix]+I[ix],1e-10,'route cell W');err(raw_E(T[ix],L[ix],S[ix],V[ix],meta['C'],f['area'][ix],Md)+I[ix]*q88.hice(T[ix]-TM),E[ix],2e-6,'route cell E');
            if r['access']:
                m=S[ix]/L[ix]/MW;pv=V[ix]*RV*T[ix]/meta['Vg']
                if I[ix]>0:
                    err(pv,raw_pi(T[ix]),1e-6,'route mixed pv');err(q88.salt.ice_x(float(T[ix]-TM)),S[ix]/(L[ix]+S[ix]),1e-10,'route mixed liquidus')
                else:
                    err(pv,raw_aw(T[ix],m)*raw_pl(T[ix]),1e-6,'route cell pv');ck(pv<raw_pi(T[ix]));ck(q88.salt.ice_x(float(T[ix]-TM))<S[ix]/(L[ix]+S[ix]))
        # ledger uses Q92 same height datum and source bank; reconstruct final.
        z=f['z'];source=route['source'];Mech=g*(source['bed_m']*ev['source']['water_kg']+float(np.sum(z*(S+W))))+ev['source']['hydro_J']+float(np.sum(.5*g*(S+L)**2/(rho*f['area'])))
        Thermal=ev['source']['thermal_J']+float(np.sum(E-.5*g*(S+L)**2/(rho*f['area'])))
        err(Mech+Thermal+ev['Dsrc']+ev['Dface']+ev['bank'],r['initial']['E'],2e-6,'route aggregate E');ck(max(r['max_error'].values())<2e-6)
        if r['access']:ck(r['phase_calls'].get('cold_single_brine_Q50')>0 and r['single_sat_residual_Pa']<1e-6)
        if n=='source_on':ck(ev['source_debit']>0);ck(r['phase_calls'].get('cold_ice_brine_equilibrium')>0)
        else:ck(ev['source_debit']==0)
res=dict(assertions=count,heldout_equilibria=160,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(res)
