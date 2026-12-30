"""Independent algebra, quadrature and held-out event / limiting cases."""
from run import Params,run,state,h,replace,HERE
import math,json
from scipy.integrate import quad
from scipy.optimize import brentq
count=0
stats={'energy_J':0.,'water_kg':0.,'salt_kg':0.,'heat_vs_volume_quadrature_J':0.,'time_vs_separated_ODE_s':0.}
def check(b):
 global count
 count+=1
 if not b:raise AssertionError(count)
def oracle_dp(p,x):
    g=1+h.R/29
    v0=p.V[0]-p.L0[0];v1=p.V[1]-p.L0[1]
    return p.P0[0]*(v0/(v0+x))**g-p.P0[1]*(v1/(v1-x))**g-2*p.gamma/p.body[0]+2*p.gamma/p.body[1]
def book(p,s):
    V=tuple(p.V[i]-s['liquid_m3'][i] for i in [0,1])
    n=[p.P0[i]*(p.V[i]-p.L0[i])/(h.R*p.T) for i in [0,1]]
    gas=sum(n[i]*29*p.T*((p.V[i]-p.L0[i])/V[i])**(h.R/29) for i in [0,1])
    cap=-sum(2*p.gamma/p.body[i]*s['liquid_m3'][i] for i in [0,1])
    return gas+cap
arch=json.loads((HERE/'results.json').read_text())
for item in arch['cases'].values():
    p=Params(**item['params']);s0=item['initial'];s=item['terminal'];x=s['x_m3'];q=item['heat_J']
    check(all(0<L<=.98*V+1e-16 for L,V in zip(s['liquid_m3'],p.V)))
    check(q>=0);check(all(abs(a-b)<1e-15 for a,b in zip(s0['gas_mol'],s['gas_mol'])))
    err=abs(book(p,s)-book(p,s0)+q);stats['energy_J']=max(stats['energy_J'],err);check(err<2e-8)
    for k,out in [('water_kg','water_kg'),('salt_kg','salt_kg')]:
        err=abs(sum(s[k])-sum(s0[k]));stats[out]=max(stats[out],err);check(err<1e-14)
    oq=quad(lambda u:oracle_dp(p,u),0,x,epsabs=1e-15)[0]
    err=abs(oq-q);stats['heat_vs_volume_quadrature_J']=max(stats['heat_vs_volume_quadrature_J'],err);check(err<2e-8)
    if x and p.G and item['stop']!=['duration']:
        ot=quad(lambda u:1/(p.G*oracle_dp(p,u)),0,x,epsabs=1e-10)[0]
        err=abs(ot-item['stop_s']);stats['time_vs_separated_ODE_s']=max(stats['time_vs_separated_ODE_s'],err);check(err<1e-5)
# Independent vapor event root closed-form: donor P falls to Pc+Pv-2gamma/r.
p=Params(guard='vapor_nucleus');v=arch['cases']['vapor_nucleus'];Pcrit=2*p.gamma/p.body[0]+p.Pv-2*p.gamma/p.nucleus_r
x=(p.V[0]-p.L0[0])*((p.P0[0]/Pcrit)**(1/(1+h.R/29))-1)
check(abs(v['terminal']['x_m3']-x)<1e-13)
check(arch['cases']['gas_entry']['stop_s']==0)
check(arch['cases']['q42']['stop_s']==0)
check(abs(arch['cases']['mirror']['terminal']['x_m3']+arch['cases']['metastable']['terminal']['x_m3'])<1e-14)
# A pressure-sensitive path with higher initial gas reaches positive equivalent final dp.
x=arch['cases']['same_pg_high']['terminal']['x_m3'];p=Params(P0=(160000.,160000.))
check(abs(oracle_dp(p,x))<1e-5)
check(arch['cases']['zero']['terminal']['x_m3']==0)
check(arch['cases']['cut']['terminal']['x_m3']==0)
q=arch['q42_positive'];err=[abs(x['oracle_x_m3']-x['actual_q42_x_m3']) for x in q];check(all(1.95<a/b<2.05 for a,b in zip(err,err[1:])))
# No fitting: 36 held-out combinations vary radius, pressure, viscosity and cutoff.
for P in (2889.1,11606.2,18131.3):
 for r in (2e-6,20e-6,100e-6):
  for mu in (.002,.01):
   for cut in ('metastable','gas_entry'):
    p=Params(P0=(P,P),body=(.0001,r),mu=mu,guard=cut)
    a=run(p,tmax=300,max_step=5.);b=run(p,tmax=300,max_step=2.5)
    check(abs(a['terminal']['x_m3']-b['terminal']['x_m3'])<5e-13)
    check(a['stop']==b['stop']);check(a['combined_energy_residual_J']<2e-8)
    check(a['water_mass_residual_kg']<1e-14)
    if cut=='gas_entry':
        check((a['stop_s']==0)==(p.entry_r>=r))
(HERE/'verification.json').write_text(json.dumps(dict(checks=count,max_errors=stats,q42_errors_m3=[abs(x['oracle_x_m3']-x['actual_q42_x_m3']) for x in q]),indent=2,sort_keys=True)+'\n')
print(count,stats)
