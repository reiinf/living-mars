"""Independent controls: force-balance limits, exact two-cell implicit bracket,
continuous ODE convergence and finite head/spill/mass ledgers."""
import json, math, random
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from model import *
HERE=Path(__file__).parent
checks=0;worst_pair=0.;worstE=0.;pair_cases=0
def check(v):
 global checks
 checks+=1
 if not v:raise AssertionError(checks)
p=Friction()
# Independent drag balance and limiting expressions (not fitted).
for h in (1e-8,1e-6,1e-4,.001,.01,.1,1,10):
 for S in (1e-5,.01,.1):
    u=float(speed(h,S,p));b=p.g*h*S;rhs=3*p.nu*u/h+p.g*p.n**2*u*u/h**(1/3)
    check(abs(rhs/b-1)<3e-15)
    check(u<=p.g*h*h*S/(3*p.nu)*(1+1e-15))
    check(u<=h**(2/3)*math.sqrt(S)/p.n*(1+1e-15))
check(abs(float(speed(1e-8,.1,p))/(p.g*1e-16*.1/(3*p.nu))-1)<1e-8)
check(abs(float(speed(10,.1,p))/(10**(2/3)*math.sqrt(.1)/p.n)-1)<1e-5)
# Independent direct scalar implicit root for random unequal cells including
# near equilibrium and large volumes, comparing physical x, NOT credit equality.
rng=random.Random(4801)
def independent_u(h,S):
    if h<=0 or S<=0:return 0.
    # Solve friction balance via rationalized algebra; independently choose
    # coefficient formulation in unmultipled force equation.
    a=3*p.nu/h;b=p.g*h*S;c=p.g*p.n**2/h**(1/3)
    return 2*b/(a+math.sqrt(a*a+4*c*b))
for _ in range(120):
    z0,z1=[rng.uniform(-1,1) for i in range(2)]
    A0,A1=[10**rng.uniform(0,3) for i in range(2)]
    h0,h1=[10**rng.uniform(-5,1) for i in range(2)]
    v0,v1=A0*h0,A1*h1;dx=10**rng.uniform(-1,2);w=10**rng.uniform(-1,2);dt=10**rng.uniform(-2,3)
    g=Grid(np.array([[z0,z1]]),np.array([[A0,A1]]),dx,w)
    v=np.array([v0,v1],float)
    H0=z0+h0;H1=z1+h1;sgn=1 if H0>H1 else -1
    Zs,Zd,As,Ad,vs,vd=(z0,z1,A0,A1,v0,v1) if sgn==1 else (z1,z0,A1,A0,v1,v0)
    head=Zs-Zd+vs/As-vd/Ad;over=vs/As-max(0,Zd-Zs)
    if head<=0 or over<=0:x=0.
    else:
        eq=head/(1/As+1/Ad);up=min(vs,eq,over*As)
        def f(q):
            h=max(0,over-q/As);S=max(0,head-q*(1/As+1/Ad))/dx
            return q-dt*w*h*independent_u(h,S)
        x=brentq(f,0,up,xtol=1e-15)
    b=face_step(g,v,(np.array([0]),np.array([1]),np.array([dx]),np.array([w])),dt,p)
    actual=abs(v[0]-v0);err=abs(actual-x);worst_pair=max(worst_pair,err);pair_cases+=1
    check(err<1e-8*max(1,x));check(np.all(v>=0));check(abs(v.sum()-v0-v1)<1e-12*max(1,v0+v1))
    # Hydrostatic PE decrease independent of model ledger.
    e0=z0*v0+z1*v1+v0*v0/2/A0+v1*v1/2/A1;e1=z0*v[0]+z1*v[1]+v[0]*v[0]/2/A0+v[1]*v[1]/2/A1
    err=abs(e0-e1-b['D']);worstE=max(worstE,err);check(err<1e-10*max(1,abs(e0),abs(e1)))
# Short-time continuous two-cell model independent solve.
g=Grid.rectangular(np.array([[0.,0.]]),1.,1.)
def rhs(t,y):
    s=max(0,.01-2*float(y[0]));h=.01-float(y[0]);return [h*independent_u(h,s)]
oracle=float(solve_ivp(rhs,[0,4],[0.],rtol=1e-12,atol=1e-15,max_step=.05).y[0,-1])
errs=[]
for d in (1.,.5,.25,.125):
    y=evolve(g,np.array([[.01,0.]]),p,4.,d,record=1)['final'][0,1]
    errs.append(abs(y-oracle))
check(all(a>b for a,b in zip(errs,errs[1:])));check(1.7<errs[-2]/errs[-1]<2.3)
r=json.loads((HERE/'results.json').read_text());q=r['cases']
for k,a in q.items():
    v=a['initial_volume_m3']
    for row in a['rows']:
        check(abs(row['liquid_m3']+row['immobile_m3']+row['infiltrated_m3']+row['evaporated_m3']-v)<1e-9*max(1.,v))
        check(row['PE_reduction_J']>=0.)
        # absolute scale depends arbitrary PE reference and packet mass.
        check(abs(row['PE_residual_J'])<1e-6*max(1.,v))
    check(all(a['rows'][i]['gross_transport_m3']<=a['rows'][i+1]['gross_transport_m3'] for i in range(len(a['rows'])-1)))
for name in ('dry','subthreshold'):
 check(q['synthetic-'+name+'-10.0']['rows'][-1]['gross_transport_m3']==0)
for k,lev,end in [('first',55/300+(.2+.05)/3,3),('cascade',(160/100+.2+.05+.4+.1)/5,5)]:
    a=np.array(q['synthetic-'+k+'-2.5']['final_volumes']).ravel()
    z=np.array(q['synthetic-'+k+'-2.5']['bed_m']).ravel()
    check(np.max(np.abs(z[1:end+1]+a[1:end+1]/100-lev))<1e-6)
    check(np.count_nonzero(a[end+1:])==0)
check(q['synthetic-immobile']['rows'][-1]['immobile_m3']==1.)
check(q['synthetic-lake-at-rest']['rows'][-1]['gross_transport_m3']<1e-10)
# Every Q46 packet uses only one explicitly declared unit source. Cold zero.
for k,a in q.items():
 if '1m2' in k:
    check(a['initial_volume_m3']==a['book_outside_pores_kg']/1000.)
    check(a['source_area_hypothesis_m2']==1.)
    if a['source_temperature_C']<0:check(a['rows'][-1]['gross_transport_m3']==0)
 if 'prefill' in k:
    check(abs(a['initial_volume_m3']+a['unused_part_of_2capacity_packet_m3']-2*a['Q46_capacity_m3'])<1e-8*max(1,a['Q46_capacity_m3']))
    if a['initial_stage_m']<a['cardinal_first_saddle_m']-1e-8:check(a['rows'][-1]['outside_initial_basin_m3']<1e-6)
out={'checks':checks,'random_pair_cases':pair_cases,'random_pair_max_abs_volume_error_m3':worst_pair,'random_pair_max_PE_error_m4':worstE,'continuous_two_cell_4s_oracle_m3':oracle,'dt_s':[1,.5,.25,.125],'continuous_two_cell_errors_m3':errs,'source_model_sha256':__import__('hashlib').sha256((HERE/'model.py').read_bytes()).hexdigest()}
(HERE/'verification.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
