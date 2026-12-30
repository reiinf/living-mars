"""Finite warm actual Q63 activity and Q88/Q86/gauge, unsupported cold guards."""
from pathlib import Path
import math,random,json,hashlib
import numpy as np
from model import *
rng=random.Random(92);count=0;worst={}
def ck(x):
    global count
    assert x;count+=1
def err(a,b,t,name):
    x=abs(a-b);worst[name]=max(worst.get(name,0.),x);ck(x<=t)
# Independently construct warm saturated finite states (incl trace salt and
# near 20wt% common boundary), then invert actual coupled energy.
for k in range(160):
    T=rng.uniform(TMIN+.001,TMAX-.001);wc=10**rng.uniform(-3,1);Xs=10**rng.uniform(-13,math.log10(.249));S=wc*Xs;C=10**rng.uniform(2,5);A=10**rng.uniform(-1,4);vg=10**rng.uniform(-2,1);Md=15000*vg/(RD*T)
    t=T-273.15;m=S/wc/MW;aw=q63.aw(t,m);pv=aw*float(q86.q51.th.psat(T,'liquid'));v=pv*vg/(RV*T);W=wc+v
    pp=q88.salt.Phases(wc,S,0.,0.,0.,0.);c=q88.Cell(wc,S,C,A)
    E=c.energy(T-TM,pp)+Md*CVD*(T-TM)+v*q86.uv(T)
    st=phase(W,S,E,C,A,vg,Md,v,True)
    err(st['T_K'],T,1e-8,'warm inverse K');err(st['vapor'],v,1e-9,'warm vapor kg');err(st['liquid_water'],wc,1e-9,'warm solvent kg')
    err(st['aw'],aw,1e-10,'actual Q63 aw');err(st['pv_Pa'],pv,1e-6,'finite pv Pa');err(st['total_E'],E,1e-6,'warm total E J')
    err(st['vapor']+st['liquid_water'],W,1e-10,'warm material kg');ck(st['dissolved_salt']==S)
# Exact dilute branch boundary and trace solvent representability.
for X in (.249999,.25,1e-16):
    T=280.;wc=1.;S=wc*X;A=1.;C=1e5;vg=.5;Md=15000*vg/(RD*T)
    aw=warm_aw(T,wc,S);v=aw*q86.psat(T)*vg/(RV*T);W=wc+v
    c=q88.Cell(wc,S,C,A);E=c.energy(T-TM,q88.salt.Phases(wc,S,0.,0.,0.,0.))+Md*CVD*(T-TM)+v*q86.uv(T)
    st=phase(W,S,E,C,A,vg,Md,v,True);err(st['liquid_water'],wc,1e-9,'edge solvent kg');err(st['vapor'],v,1e-9,'edge vapor kg')
# Sealed cold/hydrate actual Q88 branch with frozen finite vapor sensible.
for j in range(80):
    T=rng.choice([245.,255.,260.,270.]);wc=10**rng.uniform(-2,1);S=wc*rng.uniform(.005,.2);C=10**rng.uniform(2,5);A=rng.uniform(.2,3.);vg=2.;Md=15000*vg/(RD*T);v=.5*q86.satmass(T,vg)
    c=q88.Cell(wc,S,C,A);p=c.assemblage(T-TM);E=c.energy(T-TM,p)+Md*CVD*(T-TM)+v*q86.uv(T)
    r=phase(wc+v,S,E,C,A,vg,Md,v,False);ck(r['aw']is None and r['peq_Pa']is None);ck(r['vapor']==v);err(r['T_K'],T,1e-8,'sealed cold T')
    for k,x in vars(p).items():err(r[k],x,1e-9,'sealed Q88 '+k)
    err(r['total_E'],E,1e-6,'sealed total E')
# Genuine unsupported cold, concentrated and dry salt controls; no cold aw.
for T,W,S in [(260.,1.,.01),(273.2,1.,.01),(280.,.01,.01),(280.,0.,.01)]:
    A=1.;C=1e5;vg=1.;Md=15000*vg/(RD*T);v=.5*q86.satmass(T,vg);c=q88.Cell(W,S,C,A)
    try:p=c.assemblage(T-TM);E=c.energy(T-TM,p)+Md*CVD*(T-TM)+v*q86.uv(T);phase(W+v,S,E,C,A,vg,Md,v,True)
    except ValueError:ck(True)
    else:ck(False)
# Random prewet small warm contact grids, no source output: finite preexisting
# liquid/solute and gas transport. Actual Q58 diss and separate energy verified.
for j in range(15):
    z=np.array([[rng.uniform(0,1)for _ in range(3)]for _ in range(2)]);grid=q88.q.q48.Grid.rectangular(z);W=np.ones(grid.shape)*rng.uniform(.5,2.);S=W*.01;T=280.;C=1e5;source=b.Ice(0,float(grid.z[0])+2.,1.,0.,100.,270.)
    a=Routing(grid,source,W,S,T,C,1.,15000.,rng.uniform(.1,.99),True).simulate([],0.,1.5,.5,.3,False,record=2)
    for k,v in a['max_error'].items():err(v,0.,1e-6,'random '+k)
    err(a['max_native_diss_error'],0.,1e-9,'actual Q58 native D')
    ck(np.all(a['fields']['liquid_water']>=0)&np.all(a['fields']['dissolved_salt']>=0)&np.all(a['fields']['vapor']>=0))
    ck(a['rows'][-1]['source_debit']==0.);err(a['rows'][-1]['max_saline_saturation_residual_Pa'],0.,1e-6,'random saline pv')
# Archive direct caloric/gas and phase inventories, salt activity using actual
# Q63 only where accepted warm saline access. No cold aw computation.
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
                w0,s0=p.totals();err(w0+float(V[idx]),float(W[idx]),1e-10,'archive cell W');err(s0,ss,1e-10,'archive cell S')
                raw=c.energy(float(t[idx]),p)+Md*CVD*(float(T[idx])-TM)+float(V[idx])*q86.uv(float(T[idx]))
                err(raw,float(E[idx]),1e-5,'archive raw E')
                if ss>0 and r['access']:
                    aw=warm_aw(float(T[idx]),float(p.liquid_water),ss);err(float(V[idx])*RV*float(T[idx])/vg,aw*q86.psat(float(T[idx])),1e-6,'archive saline pv')
            a=r['rows'][0];end=r['rows'][-1];err(float(S.sum()),float(np.asarray(r['initial_S']).sum()),1e-10,'archive total S')
            err(float(W.sum())+end['source']['water_kg'],float(np.asarray(r['initial_W']).sum())+a['vapor_initial']+a['source']['water_kg'],1e-8,'archive total W')
            err(end['vapor_net'],end['vaporize']-end['deposit'],1e-9,'archive vapor balance')
            if not r['access']:ck(end['vapor_net']==0.)
        ref=x['cases']['pure_warm'];err(ref['Q86_liquid_L1_kg'],0.,1e-8,'actual Q86 liquid limit');err(ref['Q86_ice_L1_kg'],0.,1e-8,'actual Q86 ice limit');err(ref['Q86_vapor_L1_kg'],0.,1e-8,'actual Q86 vapor limit')
        ck(x['cases']['salted_cold_reject']['status']=='rejected')
res=dict(assertions=count,random_warm_phase=160,random_cold_sealed=80,random_route_grids=15,worst_absolute=worst)
(HERE/'verification.json').write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+'\n');print(res)
