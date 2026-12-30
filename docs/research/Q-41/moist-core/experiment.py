"""Matched phase/no-phase numerical controls and restricted entropy diagnostic.
Not a forecast. Constant composition entropy tested only when phase inactive or
strictly unsaturated; the general variable-composition entropy pair is open.
"""
from coupled import *
import json
from dataclasses import replace


def diagnostics(q,m,p):
    s,u,T,PI,w,v,d,i,C,R=quantities(q,p);a=m.area
    grad=np.array([1.,0.,0.])-m.xyz[:,0,None]*m.xyz;avg=lambda x:float(a@x/a.sum())
    j=j_density(q,m,p)
    return dict(total_kg=float(a@s),dry_kg=float(a@d),water_kg_m2=avg(w),ice_kg_m2=avg(i),vapour_kg_m2=avg(v),
        max_wind=float(np.linalg.norm(u,axis=1).max()),rms_wind=float(np.sqrt(avg(np.sum(u*u,axis=1)))),projected_wind=avg(np.sum(u*grad,axis=1)),
        T_range=[float(T.min()),float(T.max())],PI_range=[float(PI.min()),float(PI.max())],surface_equiv_pressure_range=[float(p.g*s.min()),float(p.g*s.max())],
        J_abs=float(a@j),J_characteristic=float(a@abs(j)))


def phase_cases(level,kind,sign,dtmax=np.inf,seconds=7200.,controls=True):
    m=Mesh(level);p=Parameters(rotation=0);x=m.xyz[:,0];s=np.full(m.n,170.)
    if kind=='low':Tbase=188.;w=.005+sign*.004*x
    elif kind=='stress':Tbase=200.;w=.17*(1+sign*.7*x)
    elif kind=='dry':Tbase=200.;w=np.zeros_like(s)
    else:raise ValueError(kind)
    T=Tbase*p.R*s/(p.R*(s-w)+p.Rv*w);q=state(s,T,w,w,m,p)
    assert np.max(abs(quantities(q,p)[3]-p.R*s*Tbase))<1e-8
    active,al=run(q,m,p,seconds,dtmax=dtmax)
    res=dict(kind=kind,level=level,cells=m.n,sign=sign,dtmax=None if np.isinf(dtmax) else dtmax,seconds=seconds,initial=diagnostics(q,m,p),projected=diagnostics(phase(q,p),m,p),active=diagnostics(active,m,p),active_ledger=al)
    assert max(abs(al[k]) for k in ('total_relative','water_relative','dry_relative','energy_relative_residual','vapour_budget_relative','axial_characteristic_relative_residual'))<1e-9
    assert al['max_supersaturation']<1e-10 and al['max_cloud_saturation_relative']<1e-10
    if controls:
        f,fl=run(q,m,p,seconds,active=False,dtmax=dtmax)
        q39,ll=moist.run(q,m,p,seconds,dtmax=dtmax)
        res.update(frozen=diagnostics(f,m,p),frozen_ledger=fl,q39_unbalanced_active=diagnostics(q39,m,p),q39_ledger=ll)
    return res,active,m


def restricted_entropy(q,r,m,p,fw,fv):
    """Fixed-composition frozen/unsaturated mixture: equivalent ideal column
    with constant R*,C*. Mass-proportional reference enthalpy cancels. Does NOT
    apply across phase changes or variable composition; no latent entropy claim.
    """
    s,u,T,*_=quantities(q,p);ss,uu,TT,*_=quantities(r,p)
    assert np.max(abs(q[:,5]/s-fw))<1e-12 and np.max(abs(r[:,5]/ss-fw))<1e-12
    assert np.max(abs(q[:,6]/s-fv))<1e-12 and np.max(abs(r[:,6]/ss-fv))<1e-12
    R=p.R*(1-fw)+p.Rv*fv;C=p.cp*(1-fw)+p.cpv*fv+p.ci*(fw-fv)
    dS=(ss-s)*(C*np.log(T)-R*np.log(s))+ss*(C*np.log1p((TT-T)/T)-R*np.log1p((ss-s)/s))
    return float(m.area@dS/(m.area@s))


def entropy_counter(level,cap=np.inf):
    m=Mesh(level);p=Parameters();fw=fv=.0002
    re=p.R*(1-fw)+p.Rv*fv;ce=p.cp*(1-fw)+p.cpv*fv
    pe=balanced.Parameters(R=re,cp=ce,g=p.g,rotation=p.rotation,drag=0.)
    b=balanced.equilibrium(m,pe,20,210);s,u,T,_=balanced.vars(b,pe);s=s*(1+.01*m.xyz[:,0])
    q=state(s,T,s*fw,s*fv,m,p,u)
    assert np.max(partial_pressure(q,p)/psat(T))<1
    r,info=run(q,m,p,3600,dtmax=cap)
    # all-vapour remains exact, so restricted entropy valid
    assert np.array_equal(r[:,5],r[:,6]) and not info['net_phase_vapour_kg']
    S=restricted_entropy(q,r,m,p,fw,fv)
    return dict(level=level,cells=m.n,dtmax=None if np.isinf(cap) else cap,entropy_change_J_kgK=S,phase_active=True,wfrac=fw,seconds=3600.,ledger=info)


if __name__=='__main__':
    rows=[]
    for level in (1,2,3):
        for sign in (-1,1):
            v,_,_=phase_cases(level,'low',sign);rows.append(v);print(json.dumps(v),flush=True)
    for sign in (-1,1):
        v,_,_=phase_cases(2,'stress',sign);rows.append(v);print(json.dumps(v),flush=True)
    v,_,_=phase_cases(1,'dry',1);rows.append(v);print(json.dumps(v),flush=True)
    for v in rows[:8]:
        a=v['active']['projected_wind'];f=v['frozen']['projected_wind'];assert v['sign']*a<0 and abs(a)>10*max(1e-10,abs(f))
    for level in (1,2,3):
        aa,bb=[v for v in rows if v['kind']=='low' and v['level']==level]
        assert abs(aa['active']['projected_wind']+bb['active']['projected_wind'])<1e-6
    assert max(rows[8][a]['rms_wind'] for a in ('active','frozen','q39_unbalanced_active'))<1e-10
    caps=(120.,60.,30.);data=[]
    for cap in caps:
        v,q,m=phase_cases(2,'stress',1,dtmax=cap,controls=False);data.append(q);print(json.dumps(v),flush=True)
    err=lambda a,b:float(np.sqrt(np.sum(m.area*np.sum((a[:,1:4]/a[:,0,None]-b[:,1:4]/b[:,0,None])**2,axis=1))/m.area.sum()))
    d=[err(data[0],data[1]),err(data[1],data[2])]
    print(json.dumps(dict(kind='time_differences',caps_s=caps,rms_wind_diffs_m_s=d,ratio=d[0]/d[1])),flush=True);assert d[1]<d[0]
    entropy=[entropy_counter(3,cap) for cap in (np.inf,30.)]
    print(json.dumps(dict(kind='restricted_entropy_counter',cases=entropy)),flush=True)
    assert max(e['entropy_change_J_kgK'] for e in entropy)<-1e-10 # retain genuine failure, no retune
