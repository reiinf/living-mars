"""Reproducible phase-domain audit, local finite and actual Q92 route tests."""
from model import *
import json,hashlib
from dataclasses import asdict
HERE=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def raw(T,w,S,C,A,Vg,pdry,rh,reference='ice'):
    Md=pdry*Vg/(RD*T);pres=q86.psat(T)if reference=='ice'else q98.supercooled(T)
    v=rh*Vg*pres/(RV*T)
    c=q88.Cell(w,S,C,A);s=c.state(T-TM,c.assemblage(T-TM))
    E=s['E']+Md*CVD*(T-TM)+v*q86.uv(T)
    return dict(W=w+v,S=S,E=E,C=C,A=A,Vg=Vg,Md=Md,oldv=v,access=True),s

def run():
    # Rule disagreements across a regular moderate concentration/T grid.
    ts=np.linspace(TMIN,TMAX,201);ms=np.linspace(.05,MMAX,119);domain=np.zeros((len(ts),len(ms),7))
    counts={'both_liquid':0,'both_ice':0,'Q46_liquid_Q50_ice':0,'Q46_ice_Q50_liquid':0}
    thresholds=[]
    for i,T in enumerate(ts):
        xi=q88.salt.ice_x(float(T)-TM);mx=xi/(1.-xi)/MW
        my=brentq(lambda mol:criteria(float(T),1.,mol*MW)['log_mu_w_minus_ice_over_RT'],.000000001,3.,xtol=1e-14)
        thresholds.append((float(T),mx,my,my-mx))
        for j,mol in enumerate(ms):
            c=criteria(float(T),1.,float(mol)*MW);x=c['x']>c['x_ice'];y=c['log_mu_w_minus_ice_over_RT']<0
            k=('both_liquid'if y else 'Q46_liquid_Q50_ice')if x else('Q46_ice_Q50_liquid'if y else 'both_ice');counts[k]+=1
            domain[i,j]=[float(T),mol,c['aw'],c['x']-c['x_ice'],c['log_mu_w_minus_ice_over_RT'],x,y]
    np.savez_compressed(HERE/'domain.npz',domain=domain,thresholds=np.asarray(thresholds))
    # Q46 heldout direct ice-liquidus points: compare activity to ice equality,
    # without using these points to tune. No inference about independent Akinfiev fit.
    hold=[]
    for dt,x in q88.salt.HOLDOUT:
        T=TM-dt;m=x*.01/(1-x*.01)/MW
        if TMIN<=T<=TMAX and m<=3.:
            a=q50.activity(T-273.15,m);ratio=q86.psat(T)/q98.supercooled(T)
            hold.append(dict(T_K=T,NaCl_wt=x,molality=m,aw=a,ice_ratio=ratio,relative_error=a/ratio-1.))
    # Archer 1992 independent thermodynamic representation, Table 9 at 273 K,
    # 0.1 MPa, four numerical test vectors in actual Q50 range; 6m is
    # deliberately excluded. Table 5 invariant coexistences delimit mineral
    # region, not a generic activity curve or pressure-specific validation.
    archer=[]
    for mol,phi in ((.1,.9316),(.5,.9108),(1.,.9157),(3.,1.0107)):
        aa=math.exp(-2.*mol*phi/55.50837);a=q50.activity(273.-273.15,mol);archer.append(dict(T_K=273.,P_MPa=.1,molality=mol,Archer_phi=phi,Archer_aw=aa,Q50_aw=a,relative_error=a/aa-1.))
    mineral=[dict(assemblage='halite+hydrohalite+solution+vapor',T_K=273.28,p_v_Pa=468.,molality=6.096),dict(assemblage='ice+hydrohalite+solution+vapor',T_K=252.15,p_v_Pa=93.,molality=5.138)]
    for d in mineral:d['wt_fraction']=d['molality']*MW/(1.+d['molality']*MW)
    defs=[('dry',268.,2.,.05,True,1.,4.),('wet',268.,2.,1.1,True,1.,4.),('sealed_dry',268.,2.,.05,False,1.,4.),('warm_Q92',281.,2.,.05,True,1.,4.),('mixed_Q98',260.,.3,.05,True,1.,4.),('single_cold_outside_m',268.,3.6,.05,True,1.,4.),('single_below_T',260.,4.7,.05,True,1.,4.),('hydrate',245.,5.,.05,True,1.,4.),('hydrate_rich',260.,10.,.05,True,1.,4.),('dry_salt',260.,.2,.05,True,0.,.01),('finite_exhaustion',268.,2.,0.,True,.01,100.),('gap_temperature',273.24,2.,.98,True,1.,.01)]
    # warm reference is actual Q86 psat, not Q98 restricted curve.
    local={}
    for name,T,mol,rh,access,w,Vg in defs:
        if name=='dry_salt':S=.1
        else:S=mol*MW*w
        x,st=raw(T,w,S,2e5,1.,Vg,15000.,rh);x['access']=access
        entry=dict(inputs=x,initial_T_K=T,initial_state=st,initial_RH=rh)
        for f,call in (('Q98',base_phase),('Q104',phase)):
            try:r=call(**x);entry[f]=dict(status='accepted',state=r,net_vapor=r['vapor']-x['oldv'])
            except Unsupported as exc:entry[f]=dict(status='rejected',reason=str(exc))
        local[name]=entry
    # Actual Q92/Q88 gravity selective route, 2x3 synthetic bed. All six
    # receiving cells deliberately given finite preexisting saline stock,
    # not a Mars resource map or assertion of true geographic chemistry.
    z=np.array([[.4,.15,0.],[.35,.1,0.]])
    grid=q88.q.q48.Grid.rectangular(z,.3,.3);source=b.Ice(0,float(grid.z[0])+2.,.5,.04,100.,272.,.001)
    W=np.array([[.64,.42,.4],[.43,.41,.38]]);S=W*MW*2.35;C=2.e5;T=270.;Vg=4.;pdry=15000.
    duration=24.;bank=2.4e4;power=[b.Power(0.,24.,1000.)];th=6.;cases={};fields={}
    for name,rh,acc,dt,enabled in [('dry',.05,True,.8,False),('near_sat',.99,True,.8,False),('sealed',.05,False,.8,False),('fine',.05,True,.4,False),('source_on',.05,True,.8,True)]:
        try:r=Routing(grid,source,W,S,T,C,Vg,pdry,rh,acc).simulate(power,bank,duration,th,dt,enabled,record=4)
        except Unsupported as e:cases[name]=dict(status='rejected',reason=str(e));continue
        f=r.pop('fields');fields.update({name+'_'+k:v for k,v in f.items()});r['field_sha']={k:hashlib.sha256(v.astype('<f8').tobytes()).hexdigest()for k,v in f.items()};r.update(status='accepted',RH=rh,access=acc,dt=dt,enabled=enabled);cases[name]=r
    controls={}
    for name,rh,acc in [('dry',.05,True),('sealed',.05,False)]:
        try:r=q98.Routing(grid,source,W,S,T,C,Vg,pdry,rh,acc).simulate(power,bank,duration,th,.8,False,record=4)
        except Unsupported as e:controls[name]=dict(status='rejected',reason=str(e));continue
        f=r['fields'];controls[name]=dict(status='accepted',L1={k:float(np.abs(a-fields[name+'_'+k]).sum())for k,a in f.items()})
    np.savez_compressed(HERE/'route.npz',z=z,area=grid.area.reshape(grid.shape),W_initial=W,S_initial=S,**fields)
    data=dict(inputs={p:sha(P/p)for p in ('Q-98/model.py','Q-92/model.py','Q-88/salt-routing/model.py','Q-86/model.py','Q-46/cold-salt/model.py','Q-45/thermo/thermo.py','Q-50/vapor-pore/model.py')},domain=dict(counts=counts,total=int(len(ts)*len(ms)),thresholds=[thresholds[i]for i in range(0,len(ts),20)],max_threshold_abs_difference=max(abs(r[3])for r in thresholds),holdouts=hold,Archer_Table9_overlap=archer,Archer_Table5_mineral_bounds=mineral,sha256=sha(HERE/'domain.npz')),local=local,route=dict(cases=cases,controls=controls,source=asdict(source),powers=[asdict(x)for x in power],parameters=dict(initial_T_K=T,C=C,Vg=Vg,pdry=pdry,duration=duration,thermal_dt=th,bank=bank),sha256=sha(HERE/'route.npz')))
    (HERE/'results.json').write_text(json.dumps(data,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
    return data
if __name__=='__main__':
    d=run();print(d['domain'])
    for n,r in d['local'].items():print(n,r['Q98']['status'],r['Q104']['status'],r['Q104'].get('state',{}).get('branch'),r['Q104'].get('net_vapor'))
    for n,r in d['route']['cases'].items():print(n,r['status'],r.get('phase_calls'),r.get('max_error'),r.get('rows',[{}])[-1].get('gross_W'),r.get('rows',[{}])[-1].get('vapor_net'),r.get('reason'))
    print(d['route']['controls'])
