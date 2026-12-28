"""Audit Q20 independently: finite-volume obstacle boundary, settled mass,
holdout-target perturbation, and replay isolation. Python standard library.
Use: python3 check_operator.py [model_dir] [hudson_csv] [repo_root]
Writes JSON stdout. This is a conservative test on invented material, not Mars data.
"""
import csv, hashlib, importlib, json, math, sys
from pathlib import Path
C=2.8365e6
M=.01801528; R=8.31446261815324
def sat(T):
    return M/(R*T)*math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
def gauss(matrix, rhs):
    a=[[*row,b] for row,b in zip(matrix,rhs)]; n=len(a)
    for k in range(n):
        best=max(range(k,n),key=lambda j:abs(a[j][k])); a[k],a[best]=a[best],a[k]
        piv=a[k][k]; assert piv
        for j in range(k+1,n):
            q=a[j][k]/piv
            for i in range(k,n+1):a[j][i]-=q*a[k][i]
    u=[0.]*n
    for j in reversed(range(n)):
        u[j]=(a[j][-1]-math.fsum(a[j][i]*u[i] for i in range(j+1,n)))/a[j][j]
    return u
def check_close(x,y,atol=2e-12,rtol=4e-9):
    assert abs(x-y)<=atol+rtol*max(abs(x),abs(y)),(x,y,x-y)
def independent_step(c,dt,hplus,hminus):
    # Solve Neumann base with one additional unknown: how much the *known*
    # interface can exchange. The saturation constraint is an affine function
    # of this total once all pore/headspace unknowns are Schur-eliminated.
    n=len(c.rho); dx=c.L/n; states=c.rho+([] if c.H is None else [c.air_rho])
    vs=[dx*c.phi]*n+([] if c.H is None else [c.H]); k=0. if c.D==0 else c.D/dx
    top=0. if not k or math.isinf(c.r_ext) else 1/(c.r_ext+dx/(2*c.D))
    if not k:return 0.,0.,states
    count=len(states); a=[[0.]*count for _ in range(count)]; particle=[v*x for v,x in zip(vs,states)]
    for j,v in enumerate(vs):a[j][j]=v
    for j in range(n-1+int(c.H is not None)):
        conduct=(k if j<n-1 else top)*dt
        for j0,j1 in ((j,j+1),(j+1,j)):
            a[j0][j0]+=conduct;a[j0][j1]-=conduct
    if c.H is None:a[n-1][n-1]+=top*dt; particle[n-1]+=top*dt*c.air_rho
    unforced=gauss(a,particle); unit=gauss(a,[1.]+[0.]*(count-1))
    unlimited=(sat(c.T)-unforced[0])/(1/(2*k*dt)+unit[0])
    lower=-min(c.cap-c.m,hminus/C) if c.m>0 or c.seed_empty else 0.
    dm=max(lower,min(c.m,hplus/C,unlimited))
    state=[m+dm*s for m,s in zip(unforced,unit)]
    dtop=top*dt*(state[n-1]-(c.air_rho if c.H is None else state[n]))
    return dm,dtop,state
def branch_oracle(mod):
    # Independent random-free factorial design; includes diffusion receiving
    # vapor from both boundary directions; total kg/m² for each step.
    cases=0;worst={'dm':0.,'external':0.,'concentration':0.,'water':0.,'latent':0.};signs=set()
    for n in (1,7):
        for H in (None,.09):
            for r_ext in (0.,240.,float('inf')):
                for d in (0.,8e-5):
                    for mode in ('empty_unseeded','empty_seeded','tiny_stock','full','baseline'):
                        m={'empty_unseeded':0.,'empty_seeded':0.,'tiny_stock':2e-9,'full':.001,'baseline':.0005}[mode]
                        c=mod.Column(m,.001,.038,.34,d,245.,[sat(245.)*(.25+3.5*(i+.3)/n) for i in range(n)],H,3.8*sat(245.),r_ext,mode!='empty_unseeded')
                        m0=c.inventory()
                        for j in range(13):
                            c.T=(213.,237.,252.,223.,242.)[j%5]
                            if H is None:c.air_rho=(.03,4.2,1.3)[j%3]*sat(c.T)
                            dt=(.011,9.,7000.,.81)[j%4]
                            hplus=(.78,1.2e6,0.,.002)[j%4]
                            hminus=(3.7e4,.015,0.,.0009)[j%4]
                            dm,dtop,sol=independent_step(c,dt,hplus,hminus); before=c.m;qo=c.heat
                            got=c.step(dt,heat_in=hplus,heat_sink=hminus)
                            mass0=got['front_kg_m2']; top0=got['upper_kg_m2'];rh=c.rho+([] if H is None else [c.air_rho])
                            for key,a,b,at in [('dm',dm,mass0,2e-14),('external',dtop,top0,2e-13),('water',c.inventory(),m0,2e-13),('latent',got['heat_J_m2'],dm*C,2e-8)]:
                                worst[key]=max(worst[key],abs(a-b)); check_close(a,b,at,2e-8)
                            for a,b in zip(sol,rh):worst['concentration']=max(worst['concentration'],abs(a-b));check_close(a,b)
                            assert min(rh)>=-2e-13 and -1e-14<=c.m<=c.cap+1e-14
                            check_close(before-c.m,dm,2e-14);check_close(c.heat-qo,C*dm,2e-8)
                            if d==0:assert got=={'front_kg_m2':0.,'upper_kg_m2':0.,'heat_J_m2':0.}
                            if math.isinf(r_ext):assert top0==0.
                            signs.add(-1 if dm<0 else 1 if dm>0 else 0);cases+=1
    assert signs=={-1,0,1}
    return {'steps':cases,'conditions':'±/0, closed or prescribed headspace, 1/7 cells, 0/finite D, finite/infinite exterior R, finite heat & capacity, empty seeded/unseeded','max_abs_errors_vs_dense_SI':worst}
def equilibrium(mod):
    # Thermodynamic endpoint not a test of time integration alone. Some
    # inventories cannot hold the saturated gas, others cannot absorb surplus.
    out=[]
    for name,m,cap,f in [('dry_exhausted',4e-7,.002,.2),('coexist_wet',.001,.002,.25),('coexist_rich',.0006,.002,2.4),('full_supersaturated',.00019,.0002,5.)]:
        t=241.;phi=.41;L=.03;h=.12;s=sat(t);c=mod.Column(m,cap,L,phi,2e-4,t,[s*f]*4,h,s*f,25.,True)
        total=c.inventory();v=phi*L+h
        predicted=min(cap,max(0.,total-v*s));gas=(total-predicted)/v
        for j in range(300):c.step(25.)
        eq=max([abs(c.air_rho-gas)]+[abs(x-gas) for x in c.rho])
        check_close(c.m,predicted,1e-12);check_close(c.air_rho,gas)
        check_close(eq,0.,4e-12);check_close(total,c.inventory(),1e-13)
        check_close(c.heat,(m-predicted)*C,1e-7)
        out.append({'case':name,'analytic_final_ice_kg_m2':predicted,'numeric_final_ice_kg_m2':c.m,'analytic_gas_kg_m3':gas,'max_conc_error_kg_m3':eq,'water_error_kg_m2':c.inventory()-total,'time_s':c.time})
    return out
def perturb(mod,path):
    rows=mod.read(path);changed=0
    edited=[dict(r) for r in rows]
    for r in edited:
        if r['split'].startswith('test_'):r['J_kg_m2_s']*=7;changed+=1
    left,right=[mod.one(x,'density','fixed',True) for x in (rows,edited)]
    ident=left['Rext600_s_m']==right['Rext600_s_m']
    def pars(d):return {k:{kk:vv for kk,vv in m.items() if kk!='score'} for k,m in d['models'].items()}
    assert ident and pars(left)==pars(right)
    assert [r['predictions'] for r in left['runs']]==[r['predictions'] for r in right['runs']]
    assert left['models']['B_bosanquet']['score']['test_pressure']['mean_abs_log']!=right['models']['B_bosanquet']['score']['test_pressure']['mean_abs_log']
    return {'held_observed_J_multiplied_by':7,'held_rows_mutated':changed,'unchanged_model_coefficients':len(pars(left)),'predictions_and_apparatus_identical':ident,'score_did_change':True}
def filehash(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def run(model,csvpath,repo=None):
    sys.path.insert(0,str(model));mod=importlib.import_module('ice_front');fit=importlib.import_module('fit')
    a=branch_oracle(mod);b=equilibrium(mod);p=perturb(fit,csvpath)
    out={'status':'audited: synthetic numerical + held-target leakage, not site validation','independent_dense':a,'closed_equilibria':b,'no_target_leak':p}
    if repo is not None:
        files={'data/world.json':'8b0f7ed92293e302c4043274cfc7cd7d2d667757f5d4dbbe24f16b58eb96214b','data/observation-clock.json':'07aea0821d8b6139958e6fa62deff66f263791e605c64c9cf761634e522f5c2f'}
        for f,sha in files.items():assert filehash(Path(repo)/f)==sha,(f,filehash(Path(repo)/f))
        out['canonical_hashes']=files
    return out
if __name__=='__main__':
    here=Path(__file__).resolve().parent
    print(json.dumps(run(Path(sys.argv[1]) if len(sys.argv)>1 else here.parent/'model',Path(sys.argv[2]) if len(sys.argv)>2 else here.parent/'observations/hudson-runs.csv', Path(sys.argv[3]) if len(sys.argv)>3 else None),indent=2,allow_nan=False))
