"""Matched active/frozen/passive sphere controls and time/mesh refinement.
All water is an explicit initial finite stock, synthetic not actual Mars map.
"""
from moist import *
import json
from pathlib import Path
# original Q37 passive tracer, exact same transport implementation
pspec=importlib.util.spec_from_file_location('q37_moist_passive',Path(__file__).resolve().parents[2]/'Q-37'/'tracer'/'shared.py')
passive=importlib.util.module_from_spec(pspec);sys.modules[pspec.name]=passive;pspec.loader.exec_module(passive)


def diagnostics(q,m,p):
    s,u,T,PI,w,v,d,ice,C,R=quantities(q,p)
    grad=np.array([1.,0.,0.])-m.xyz[:,0,None]*m.xyz
    a=m.area;avg=lambda x:float(a@x/a.sum())
    mass=float(a@s)
    return dict(total_kg=mass,dry_kg=float(a@d),water_kg=float(a@w),water_kg_m2=avg(w),vapor_kg_m2=avg(v),ice_kg_m2=avg(ice),
      T_min_K=float(T.min()),T_max_K=float(T.max()),T_mean_K=avg(T),PI_min_N_m=float(PI.min()),PI_max_N_m=float(PI.max()),
      surface_equiv_p_min_Pa=float(p.g*s.min()),surface_equiv_p_max_Pa=float(p.g*s.max()),
      max_wind_m_s=float(np.linalg.norm(u,axis=1).max()),rms_wind_m_s=float(np.sqrt(avg(np.sum(u*u,axis=1)))),
      projected_wind_m_s=avg(np.sum(u*grad,axis=1)),cloudy_area_fraction=avg(ice>1e-13))


def passive_diagnostics(q,w,m,p):
    d,u,T,PI=dry.vars(q,p);a=m.area;avg=lambda x:float(a@x/a.sum())
    # d and q are from actual Q37 run; passive w is kg per m²
    vratio,iratio=passive.partition(w/d,T,p.g*d)
    vm=vratio*d;im=iratio*d;grad=np.array([1.,0.,0.])-m.xyz[:,0,None]*m.xyz
    # Optional same saturation closure (without latent heat) for diagnostic comparison
    vMK=sat_v(T,d+w,w,p)
    return dict(dry_kg=float(a@d),water_kg=float(a@w),water_kg_m2=avg(w),vapor_kg_m2=avg(vm),ice_kg_m2=avg(im),
                MK_ice_kg_m2=avg(w-vMK),T_min_K=float(T.min()),T_max_K=float(T.max()),T_mean_K=avg(T),
                PI_min_N_m=float(PI.min()),PI_max_N_m=float(PI.max()),surface_equiv_p_min_Pa=float(p.g*d.min()),surface_equiv_p_max_Pa=float(p.g*d.max()),
                max_wind_m_s=float(np.linalg.norm(u,axis=1).max()),rms_wind_m_s=float(np.sqrt(avg(np.sum(u*u,axis=1)))),
                projected_wind_m_s=avg(np.sum(u*grad,axis=1)),cloudy_area_fraction=avg(im>1e-13))


def scenario(level,kind,sign,dtmax=np.inf,seconds=7200.,controls=True):
    m=Mesh(level);p=Parameters(rotation=0);x=m.xyz[:,0];s=np.full(m.n,170.)
    if kind=='low':Tbase=188.;w=.005+sign*.004*x # <= Q13 10 g/m2 envelope, conditional not measured
    elif kind=='stress':Tbase=200.;w=.17*(1+sign*.7*x) # Q37 order perturbation, not present Mars
    elif kind=='dry':Tbase=200.;w=np.zeros_like(s)
    else:raise ValueError(kind)
    vx=w.copy();T=Tbase*p.R*s/(p.R*(s-w)+p.Rv*vx)
    q=state(s,T,w,vx,m,p)
    assert np.max(abs(quantities(q,p)[3]-p.R*s*Tbase))<1e-8
    initial=diagnostics(q,m,p);projected=diagnostics(phase(q,p),m,p)
    active,al=run(q,m,p,seconds,dtmax=dtmax)
    res=dict(level=level,cells=m.n,kind=kind,sign=sign,dtmax=None if np.isinf(dtmax) else dtmax,seconds=seconds,initial=initial,initial_projected=projected,active=diagnostics(active,m,p),active_ledger=al)
    assert max(abs(al[k]) for k in ('total_relative','water_relative','dry_relative','energy_relative_residual','vapour_budget_relative'))<1e-11
    assert al['max_supersaturation']<1e-10 and al['max_cloud_saturation_relative']<1e-10
    if controls:
        frozen,fl=run(q,m,p,seconds,active=False,dtmax=dtmax)
        res.update(frozen=diagnostics(frozen,m,p),frozen_ledger=fl)
        # Matched Q37 passive: same dry mass profile, same initially flat integrated
        # gas pressure, same finite water stock, but dry energy excludes water.
        d=s-w;td=Tbase*s/d;dq=dry.state(d,td,m,p)
        led=passive.Ledger(d*m.area,w/d)
        dqi=passive_diagnostics(dq,w,m,p)
        dqf,dl=dry.run(dq,np.zeros(m.n),m,p,seconds,on_step=led.callback)
        res.update(passive_initial=dqi,passive=passive_diagnostics(dqf,led.ext[0]/m.area,m,p),passive_ledger=dl,passive_tracer_ledger=led.stats)
        assert led.stats['inventory_error']<1e-12
    return res,active,m

if __name__=='__main__':
    rows=[]
    for level in (1,2,3):
        for sign in (-1,1):
            v,_,_=scenario(level,'low',sign);rows.append(v);print(json.dumps(v),flush=True)
    for sign in (-1,1):
        v,_,_=scenario(2,'stress',sign);rows.append(v);print(json.dumps(v),flush=True)
    v,_,_=scenario(1,'dry',1);rows.append(v);print(json.dumps(v),flush=True)
    # Exact same discretisation and finite starting state. Only timestep cap varied.
    caps=(120.,60.,30.);data=[]
    for cap in caps:
        v,q,m=scenario(2,'stress',1,dtmax=cap,controls=False);rows.append(v);data.append(q);print(json.dumps(v),flush=True)
    err=lambda a,b:float(np.sqrt(np.sum(m.area*np.sum((a[:,1:4]/a[:,0,None]-b[:,1:4]/b[:,0,None])**2,axis=1))/m.area.sum()))
    # Require correct sign and stronger active signal than frozen/passive matched controls.
    for v in rows[:8]:
        sign=v['sign'];a=v['active']['projected_wind_m_s'];f=v['frozen']['projected_wind_m_s'];pp=v['passive']['projected_wind_m_s'];assert sign*a<0 and abs(a)>10*max(1e-10,abs(f),abs(pp))
    for level in (1,2,3):
        aa,bb=[v for v in rows if v['kind']=='low' and v['level']==level]
        assert abs(aa['active']['projected_wind_m_s']+bb['active']['projected_wind_m_s'])<2e-6
    assert max(rows[8][a]['rms_wind_m_s'] for a in ('active','frozen','passive'))<1e-10
    tdiff=[err(data[0],data[1]),err(data[1],data[2])]
    print(json.dumps(dict(kind='time_differences',caps_s=caps,rms_wind_diffs_m_s=tdiff,ratio=tdiff[0]/tdiff[1])),flush=True)
    assert tdiff[1]<tdiff[0]
