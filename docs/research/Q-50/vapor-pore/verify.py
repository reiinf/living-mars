import math,json
from pathlib import Path
import model as m
q=m.q
count=0;worst={}
def check(a,desc):
    global count
    count+=1
    if not a:raise AssertionError(desc)
def close(a,b,tol,desc):
    worst[desc]=max(worst.get(desc,0.),abs(a-b));check(abs(a-b)<=tol,(desc,a,b,tol))
def indep(fr):
    p=fr['pore'];g=fr['gas'];s=fr['phase'];T=g['T'];ni=g['inert'];nv=g['vapor']
    close(s['liquid_water']+s['ice']+s['hh_water'],p['W'],2e-12,'phase water')
    close(s['dissolved_salt']+s['halite']+s['hh_salt'],p['S'],2e-12,'phase salt')
    V=p['V']-s['liquid_water']/1000-s['dissolved_salt']/2160-s['ice']/917-(s['hh_salt']+s['hh_water'])/p['rho_hh']-s['halite']/2160
    close(s['void'],V,1e-14,'void')
    R=8.31446261815324;MW=.01801528
    close(fr['P_Pa'],(ni+nv)*R*T/V,1e-8,'gas pressure')
    close(fr['Pv_Pa'],nv*R*T/V,1e-9,'vapor pressure')
    check(min(p['W'],p['S'],ni,nv)>=0,'stocks')
    U=ni*g['Cvi']*T+nv*(2.5008e6*MW-R*273.15+3*R*(T-273.15))
    close(p['E'],s['E'],1e-7,'phase E')
    return (p['W']+nv*MW,p['S'],ni,p['E']+U-p['Pc']*s['liquid_volume'])
def bundle(fr):
    return [math.fsum(x) for x in zip(*(indep(x) for x in fr))]
def same(a,b):
    for x,y,tol,d in zip(a,b,[2e-12,2e-12,1e-14,2e-7],['total water','total salt','inert','total energy']):close(x,y,tol,d)
d=json.loads(Path('results.json').read_text())
for name,o in d['local'].items():
    same(bundle(o['initial']),bundle(o['final']))
    e=o['exchange']
    if 'residual_Pa' in e:
        if e['status']=='dry':
            check(e['residual_Pa']<0,'dry inequality');check(o['final'][0]['pore']['W']==0,'dry exhausted')
        else:close(e['pv_Pa'],e['peq_Pa'],1e-6,'equilibrium')
        close(e['dE_cond_J']+e['dU_gas_J'],0,2e-7,'exchange E')
    if name in ['condensation','frost']:check(e['dv_kg']<0 and e['dE_cond_J']>0,'condensation heat')
    if name in ['evaporation','sublimation','dry_limited']:check(e['dv_kg']>0 and e['dE_cond_J']<0,'evaporation cooling')
for name,o in d['network'].items():
    base=bundle(o['initial'])
    for fr in [o['final'],*(i['frame'] for i in o['history'])]:same(base,bundle(fr))
    for h in o['history']:
        for e in h['info']['exchange']:
            if 'residual_Pa' in e:close(e['residual_Pa'],0.,1e-6,'equilibrium')
        check(h['info']['hydraulic']['dissipated_J']>=0,'hydraulic dissipation')
a=d['network']
check(a['coupled']['net_kg']>0,'nonzero causal flow')
for name in ['disabled','cut_path','ice_blocked']:close(a[name]['gross_kg'],0.,1e-15,'no flow')
close(a['coupled']['net_kg'],-a['reverse']['net_kg'],1e-14,'reverse')
check(abs(a['refined']['net_kg']/a['coupled']['net_kg']-1)<.015,'refinement')
# Compare actual Q48 dry control at nonzero pressure difference, with latent phase.
ns=[q.make(1,.04,-2),q.make(.5,.025,-7)]
e=q.Tube(0,1,.0004,.1,.004,K=5.)
gs=[m.gas(n,p,0.) for n,p in zip(ns,[14000,10000])]
old=[q.Gas(g.inert,g.T,g.Cvi) for g in gs]
a,b,r=m.step(ns,[e],gs,15,[False,False])
x,y,z=q.step(ns,[e],old,15)
for i in range(2):
    for k in ('W','S','E'):close(getattr(a[i],k),getattr(x[i],k),1e-10,'actual Q48 dry')
    close(b[i].T,y[i].T,1e-12,'actual Q48 dry gas T')
close(r['hydraulic']['moves'][0]['water_kg'],z['moves'][0]['water_kg'],1e-15,'actual Q48 dry flow')
# Independent direct table-row arithmetic, then check ice coexistence thermodynamic constraint.
for t,A,b0,b1,C in [(0,.3764,.04957,.2465,.002567),(-5,.3737,.04164,.2366,.003135),(-10,.3709,.03218,.2240,.003825)]:
    for mol in [0,.02,.1,.5,1.,2.,3.]:
        s=math.sqrt(mol);phi=1-A*s/(1+1.2*s)+mol*(b0+b1/math.exp(2*s))+2*C*mol**2
        close(m.activity(t,mol),math.exp(-2*mol*phi/55.50837),1e-14,'Pitzer table')
    if t<0:
        X=q.cold.ice_x(t);mol=X/(1-X)/m.MS
        if mol<=3:check(abs(m.activity(t,mol)*m.p_liq(t+273.15)/m.p_ice(t+273.15)-1)<.01,'independent liquidus compatibility')
# Metastable/high salt guards: no vapor extrapolation, no capillary/hydrate assumptions.
for n in [q.make(1,.22,-10),q.make(1,.04,-12),q.make(.5,.1,-23),q.make(0,.1,-5),q.make(1,.04,-2,Pc=1.)]:
    g=m.gas(n,10000.,0.)
    try:m.exchange(n,g);ok=False
    except ValueError:ok=True
    check(ok,'unsupported active branch rejected')
    a,b,e=m.exchange(n,g,False);check(a==n and b==g,'inaccessible exact no-op')
# Actual adiabatic fixed-vapor work independent ideal-gas first law.
g=m.Mix(.02,.001,260.);h=g.update(.004,.003);cv=g.inert*g.Cvi+g.vapor*3*m.R
close(h.U()-g.U(),cv*260*((4/3)**(m.R/g.Cv)-1),1e-10,'adiabatic mixture work')
out={'checks':count,'worst_absolute':worst}
Path('verification.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
