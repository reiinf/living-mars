"""Frozen pressure, temperature and thickness blocks; runs are measured Hudson 2007.
Stdlib only. python fit.py [../observations/hudson-runs.csv] [results.json].
No fitted D or corrections from the article are read; ledger state is part of
the dynamic module, not used as a fitting coefficient for steady lab slopes.
"""
import csv, json, math, sys
from pathlib import Path
from collections import Counter
from ice_front import TREF,PREF,ps_ice,p_to_rho
from statistics import median

MOL=['C0_reference_L','C1_constant_D','F_molecular','K_wall','B_bosanquet']
GAPS=['fixed','gas','none']
DRIVERS=['density','mass_mean','mole_stefan']
REF_L=.05
def label(r):
    g=r['group']
    if g=='warm_CO2_600' and r['chamber']=='plastic_warm_Sept':return 'test_chamber'
    if g in ('warm_CO2_600','pressure_294','pressure_1173'):return 'dev'
    if g in ('pressure_2917','pressure_5880'):return 'test_pressure'
    if g=='cold_CO2_600':return 'test_temperature_chamber'
    if g=='JSC_Mars_1':return 'dev_JSC'
    return 'not_bead_or_JSC'
def read(path):
    with open(path,newline="") as src:
        rows=list(csv.DictReader(src))
    for r in rows:
        for k in ('P_Pa','Tice_K','Tair_K','RH_pct','J_kg_m2_s','mean_c','thickness_m','delta_rho_kg_m3'):
            r[k]=float(r[k])
        ti=r['Tice_K'];ta=r['Tair_K'];P=r['P_Pa']
        pi=ps_ice(ti);pa=ps_ice(ta)*r['RH_pct']/100
        xi=pi/P;xa=pa/P
        if not 0<=min(xi,xa)<=max(xi,xa)<1:raise ValueError("inadmissible boundary")
        r.update(T_use=(ti+ta)/2,xi=xi,xa=xa,observed_mean_c=r['mean_c'],
                 rho_reconstructed=p_to_rho(pi,ti)-p_to_rho(pa,ta),split=label(r))
        z=r['delta_rho_kg_m3']
        r['density']=z
        r['mass_mean']=z/(1-r['mean_c'])
        r['mole_stefan']=z*(math.log1p(-xa)-math.log1p(-xi))/(xi-xa) if xi!=xa else z/(1-xi)
    return rows

def wts(rs):
    # equal grp -> chamber day -> same-day replicate conditions
    a=Counter((r['group'],r['date']) for r in rs); b=Counter(k[0] for k in a)
    return [1/(len(b)*b[r['group']]*a[r['group'],r['date']]) for r in rs]

def argmin(fun,a,b,n=40):
    """Bounded scalar minimization with endpoints as candidates; no winner selection on test."""
    x0,x1=a,b;f=(math.sqrt(5)-1)*.5
    x=b-f*(b-a);y=a+f*(b-a);u,v=fun(x),fun(y)
    for _ in range(n):
        if u>v:a=x;x=y;u=v;y=a+f*(b-a);v=fun(y)
        else:b=y;y=x;v=u;x=b-f*(b-a);u=fun(x)
    return min((x0,x1,x,y),key=fun)
def apparatus(rs,driver,case):
    rows=[r for r in rs if r['group']=='warm_CO2_600' and r['chamber']=='steel_warm'];w=wts(rows)
    if case=='none':return 0.
    # Shared 600 Pa extrapolated series intercept, log error. R(L)=R50*[z+(1-z)*L/refL].
    def eval_(z,ret=False):
        l=[math.log(r[driver]/r['J_kg_m2_s']/(z+(1-z)*r['thickness_m']/REF_L)) for r in rows]
        m=sum(i*j for i,j in zip(l,w))
        return math.exp(m)*z if ret else sum(j*(i-m)**2 for i,j in zip(l,w))
    z=argmin(eval_,0.,1.);return eval_(z,True)
def ext(r,r0,case):return r0*(r['P_Pa']/PREF)*(TREF/r['T_use'])**1.5 if case=='gas' else r0
def factor(r,mode,f):
    if mode in MOL[:2]:return 1.
    t=TREF/r['T_use'];return f*r['P_Pa']/PREF*t**1.5+(1-f)*t**.5
def L_used(r,mode):return REF_L if mode==MOL[0] else r['thickness_m']
def fit(rs,mode,driver,r0,case):
    w=wts(rs);r1=[ext(r,r0,case) for r in rs];l=[L_used(r,mode) for r in rs]
    j=[r['J_kg_m2_s'] for r in rs];g=[r[driver] for r in rs]
    def sol(f):
        l2=[a*factor(r,mode,f) for r,a in zip(rs,l)]
        def loss(u):
            x=math.exp(u)
            return sum(wi*(math.log((rr+ll*x)*o/b))**2 for rr,ll,wi,o,b in zip(r1,l2,w,j,g))
        u=argmin(loss,math.log(1),math.log(1e8),36)
        return loss(u),math.exp(-u)
    f=1 if mode==MOL[2] else (0 if mode!=MOL[-1] else argmin(lambda x:sol(x)[0],0.,1.,28))
    e,d=sol(f)
    return dict(mode=mode,Dref_m2_s=d,reference_molecular_fraction=(f if mode not in MOL[:2] else None),
                Dm_bulk_ref_m2_s=(d/f if mode in (MOL[2],MOL[4]) and f>0 else None),
                Dk_bulk_ref_m2_s=(d/(1-f) if mode in (MOL[3],MOL[4]) and f<1 else None),fit_weighted_squared_log=e)
def predict(r,m,driver,r0,case):
    rr=ext(r,r0,case);mode=m['mode'];D=m['Dref_m2_s']/factor(r,mode,m['reference_molecular_fraction'] or 0)
    return (r[driver]/(rr+L_used(r,mode)/D),rr,D)
def metrics(rs,ys):
    if not rs:return None
    w=wts(rs);logr=[math.log(y/r['J_kg_m2_s']) for r,y in zip(rs,ys)];d=[y-r['J_kg_m2_s'] for r,y in zip(rs,ys)]
    return dict(n=len(rs),families=sorted(set(r['group'] for r in rs)),dates=len(set((r['group'],r['date']) for r in rs)),
                mean_abs_log=sum(wi*abs(z) for wi,z in zip(w,logr)),mean_signed_log=sum(wi*z for wi,z in zip(w,logr)),
                mae_mg_m2_s=1e6*sum(wi*abs(z) for wi,z in zip(w,d)),bias_mg_m2_s=1e6*sum(wi*z for wi,z in zip(w,d)),
                unweighted_mean_abs_log=sum(abs(z) for z in logr)/len(rs))
def one(rs,driver,case,extra=False):
    tr=[r for r in rs if r['split']=='dev'];ev=[r for r in rs if r['material']=='beads40_70um' and r['gas']=='CO2']
    r0=apparatus(tr,driver,case); models={};preds={}
    for mode in MOL:
        m=fit(tr,mode,driver,r0,case);preds[mode]={r['run_id']:predict(r,m,driver,r0,case) for r in ev};m['score']={}
        for split in ('dev','test_pressure','test_chamber','test_temperature_chamber','pressure_2917','pressure_5880','pressure_294','pressure_1173','warm_CO2_600'):
            g=[r for r in ev if r['split']==split or (r['group']==split and (split!='warm_CO2_600' or r['split']=='dev'))]
            if g:m['score'][split]=metrics(g,[preds[mode][r['run_id']][0] for r in g])
        models[mode]=m
    out=dict(gradient=driver,gap=case,Rext600_s_m=r0,models=models)
    if extra:
        out['runs']=[dict(run=r['run_id'],date=r['date'],chamber=r['chamber'],group=r['group'],split=r['split'],P=r['P_Pa'],L=r['thickness_m'],x_ice=r['xi'],x_ambient=r['xa'],T=r['T_use'],gradient_kg_m3=r[driver],J_obs_kg_m2_s=r['J_kg_m2_s'],predictions={mode:dict(J_kg_m2_s=preds[mode][r['run_id']][0],Rext_s_m=preds[mode][r['run_id']][1],D_bulk_m2_s=preds[mode][r['run_id']][2]) for mode in MOL}) for r in ev]
    return out

def thickness_cv(rows):
    gr='density';case='fixed';steel=[r for r in rows if r['group']=='warm_CO2_600' and r['chamber']=='steel_warm']
    # Group by nominal 1,2,5,10 cm, not rounded individual thickness.
    def thickness(r):return min([1,2,5,10],key=lambda x:abs(r['thickness_m']*100-x))
    by={};total={mo:[] for mo in MOL};all_rows=[]
    for thick in sorted(set(map(thickness,steel))):
        tr=[r for r in rows if r['split']=='dev' and not (r['group']=='warm_CO2_600' and thickness(r)==thick)]
        ev=[{**r,'group':'L_%scm'%thick} for r in steel if thickness(r)==thick]
        if not ev:continue
        r0=apparatus(tr,gr,case);scores={};all_rows.extend(ev)
        for mo in MOL:
            m=fit(tr,mo,gr,r0,case);ys=[predict(r,m,gr,r0,case)[0] for r in ev]
            total[mo]+=ys;scores[mo]=metrics(ev,ys)
        by[str(thick)]={'Rext_each_dev':r0,'ids':[r['run_id'] for r in ev],'score':scores}
    return {'details':by,'all_blocked':{mo:metrics(all_rows,ys) for mo,ys in total.items()}}
def material_dev(rows):
    jsc=[r for r in rows if r['split']=='dev_JSC'];out={}
    # Unknown physical chamber of these runs, no transplant of bead apparatus.
    # Its R and D are confounded. Compare zero vs bead R sensitivity, retain per-row D.
    for d in DRIVERS:
        out[d]={}
        for gap in GAPS:
            r0=apparatus([r for r in rows if r['split']=='dev'],d,gap)
            m=fit(jsc,MOL[1],d,r0,gap)
            out[d][gap]={'conditional_Dref_m2_s':m['Dref_m2_s'],'assumed_Rext600_s_m':r0,'n':len(jsc),
                         'individual_apparent_D_m2_s':{r['run_id']:r['thickness_m']/(r[d]/r['J_kg_m2_s']-ext(r,r0,gap)) for r in jsc if r[d]/r['J_kg_m2_s']>ext(r,r0,gap)}}
    return out
def make(path):
    rs=read(path);s=[one(rs,v,g,g=='fixed' and v=='density') for v in DRIVERS for g in GAPS]
    return dict(version='q20-model-1',dev_groups=['warm_CO2_600 steel','pressure_294','pressure_1173'],pressure_test_groups=['pressure_2917','pressure_5880'],gradient_and_resistance_sensitivity=s,
                leave_entire_dev_thickness_out=thickness_cv(rs),jsc_separate_development=material_dev(rs),
                P_and_T_domain_beads=dict(P_Pa=[min(r['P_Pa'] for r in rs if r['material']=='beads40_70um'),max(r['P_Pa'] for r in rs if r['material']=='beads40_70um')],iceT_K=[min(r['Tice_K'] for r in rs if r['material']=='beads40_70um'),max(r['Tice_K'] for r in rs if r['material']=='beads40_70um')]))
if __name__=='__main__':
    base=Path(__file__).resolve().parent
    i=Path(sys.argv[1]) if len(sys.argv)>1 else base.parent/'observations/hudson-runs.csv'
    dest=Path(sys.argv[2]) if len(sys.argv)>2 else base/'chamber-results.json'
    dest.write_text(json.dumps(make(i),ensure_ascii=False,indent=2,allow_nan=False)+'\n')
