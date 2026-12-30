"""Independent finite-volume oracle (does not import Q42 or the Q44 runner)."""
import math,json
from pathlib import Path
p=Path(__file__).parent
d=json.loads((p/'results.json').read_text())
cases=d['cases']; nchecks=0; worst={'stocks':0.,'energy':0.,'ode_volume_m3':0.,'vented_analytic_m3':0.}
def check(ok): 
    global nchecks
    nchecks+=1
    assert ok
def close(a,b,t):check(abs(a-b)<=t)
for name,c in cases.items():
    if 'rejected' in c:continue
    nodes=c['initial_nodes'];gases=c['initial_gases'];edge=c['tubes'][0]
    ratio=nodes[0]['s']/nodes[0]['w']; vkg=.001+ratio/2160
    G=math.pi*edge['r']**4/(8*edge['mu']*edge['L'])
    su=c['suctions_Pa'];z=[x['z'] for x in nodes]
    a=c['curve']['0.0']; w0=a['water_by_cell_kg']
    for t,b in c['curve'].items():
        W=b['water_by_cell_kg']; S=b['salt_by_cell_kg']; D=b['carbon_by_cell_mol']; M=b['energy_J']; gas=b['gas_energy_J']
        for k,vals in [('water_by_cell_kg',W),('salt_by_cell_kg',S),('carbon_by_cell_mol',D)]:
            err=abs(math.fsum(vals)-math.fsum(a[k]));worst['stocks']=max(worst['stocks'],err);check(err<1e-10)
        Ucap=-math.fsum(su[i]*(W[i]*.001+S[i]/2160) for i in range(2))
        Ug=math.fsum(3.71*z[i]*(W[i]+S[i]) for i in range(2))
        U=math.fsum([*M,*gas,Ucap,Ug,b['vent_work_J']]); E0=a['combined_J']
        err=abs(U-E0);worst['energy']=max(worst['energy'],err);check(err<1e-5)
        if all(x['ambient_Pa'] is not None for x in gases):
            dp=gases[0]['ambient_Pa']-gases[1]['ambient_Pa']; x=min(w0[0]*vkg,G*dp*float(t)*3600.)
            err=abs((W[1]-w0[1])*vkg-x);worst['vented_analytic_m3']=max(worst['vented_analytic_m3'],err);check(err<2e-12)
        else:
            gamma=1+8.31446261815324/gases[0]['Cv']
            V0,V1=a['void_m3'];P0,P1=a['pressure_Pa']
            def f(x):return G*(P0*(V0/(V0+x))**gamma-P1*(V1/(V1-x))**gamma)
            x=0.;dt=.5
            for _ in range(round(float(t)*3600/dt)):
                k1=f(x);k2=f(x+dt*k1/2);k3=f(x+dt*k2/2);k4=f(x+dt*k3)
                x+=dt*(k1+2*k2+2*k3+k4)/6
            err=abs((W[1]-w0[1])*vkg-x);worst['ode_volume_m3']=max(worst['ode_volume_m3'],err);check(err<1e-6)
        check(b['dissipated_J']>=-1e-12)
        check(max(b['ice'])<=0.)
# exact initial flux relations independently
for mode in ('sealed','vented'):
    close(cases[f'{mode}_0.0027']['initial_nominal_flow_m3_s']/cases[f'{mode}_0.0018']['initial_nominal_flow_m3_s'],2/3,1e-14)
close(cases['radius_0.0002']['initial_nominal_flow_m3_s']/cases['vented_0.0027']['initial_nominal_flow_m3_s'],1/16,1e-14)
close(cases['radius_0.0008']['initial_nominal_flow_m3_s']/cases['vented_0.0027']['initial_nominal_flow_m3_s'],16,1e-13)
check(all(not x['within_measured_table_bracket'] for x in d['scenario_scalar_diagnostic']))
out={'checks':nchecks,'worst':worst}
(p/'verification.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
