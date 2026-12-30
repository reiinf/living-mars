"""Independent audit of archived Q42 trajectories, finite stocks and references."""
from pathlib import Path
import math,json
HERE=Path(__file__).parent
d=json.loads((HERE/'results.json').read_text())
obs=json.loads((HERE/'observations.json').read_text())
ctx=json.loads((HERE.parents[1]/'Q-44/context/snapshot.json').read_text())
cases=d['cases']; n=0
worst=dict(stocks=0.,energy=0.,ode_volume=0.,vented_exact_volume=0.,flux=0.)
def test(ok):
 global n
 n+=1
 if not ok:raise AssertionError(n)
def close(a,b,t):test(abs(a-b)<=t)
for name,c in cases.items():
 a=c['curve']['0.0'];w0=a['water_by_cell_kg']
 nodes=c['initial_nodes'];gases=c['initial_gases'];edge=c['tubes'][0]
 rs=nodes[0]['s']/nodes[0]['w'];vkg=.001+rs/2160;rho=(1+rs)/vkg
 gamma=1+8.31446261815324/29.
 G=math.pi*edge['r']**4/(8*edge['mu']*edge['L'])
 su=c['suctions_Pa'];z=[x['z'] for x in nodes]
 dp0=a['pressure_Pa'][0]-a['pressure_Pa'][1]-su[0]+su[1]+rho*3.71*(z[0]-z[1])
 err=abs(c['nominal_volume_m3_s']-G*dp0);worst['flux']=max(worst['flux'],err);test(err<1e-18)
 for t,b in c['curve'].items():
    W=b['water_by_cell_kg'];S=b['salt_by_cell_kg'];D=b['carbon_by_cell_mol'];M=b['energy_J'];gas=b['gas_energy_J']
    for k,v in [('water_by_cell_kg',W),('salt_by_cell_kg',S),('carbon_by_cell_mol',D)]:
        e=abs(math.fsum(v)-math.fsum(a[k]));worst['stocks']=max(worst['stocks'],e);test(e<1e-10)
    cap=-sum(su[i]*(W[i]*.001+S[i]/2160) for i in range(2))
    grav=sum(3.71*z[i]*(W[i]+S[i]) for i in range(2))
    E=math.fsum([*M,*gas,cap,grav,b['vent_work_J']]); err=abs(E-a['combined_J']); worst['energy']=max(worst['energy'],err);test(err<1e-5)
    test(b['dissipated_J']>=-1e-12);test(max(b['ice'])<=0.)
    vnow=(W[1]-w0[1])*vkg
    if all(x['ambient_Pa'] is not None for x in gases):
        x=min(w0[0]*vkg,G*dp0*float(t)*3600.)
        e=abs(vnow-x);worst['vented_exact_volume']=max(worst['vented_exact_volume'],e);test(e<1e-11)
    else:
        V0,V1=a['void_m3'];P0,P1=a['pressure_Pa']
        def f(x):return G*(P0*(V0/(V0+x))**gamma-P1*(V1/(V1-x))**gamma-su[0]+su[1]+rho*3.71*(z[0]-z[1]))
        x=0.;dt=.5
        for _ in range(round(float(t)*3600/dt)):
            k1=f(x);k2=f(x+dt*k1/2);k3=f(x+dt*k2/2);k4=f(x+dt*k3)
            x+=dt*(k1+2*k2+2*k3+k4)/6
        e=abs(vnow-x);worst['ode_volume']=max(worst['ode_volume'],e);test(e<1e-6)
for s in ('valles','hellas'):
    q=lambda tag:cases[s+'/vented/'+tag]['nominal_volume_m3_s']
    close(q('half_r')/q('warm'),1/16,1e-14)
    close(q('double_r')/q('warm'),16,1e-13)
    close(q('pressure100kPa'),q('warm'),1e-18)
    close(q('capillary_only'),q('warm'),1e-18)
    test(q('equal_head')==0.)
    close(q('warm')/q('Q42_const'),.0018/(d['sites'][s]['mu_lab_mPa_s']*1e-3),1e-14)
    close(q('mu_plus5pct')/q('warm'),1/1.05,1e-14)
    close(q('mu_minus5pct')/q('warm'),1/.95,1e-14)
# Independent direct bilinear reconstruction from nearest A corners / reciprocal T in log eta.
for s in ctx['rows']:
    name=s['siteId'];m=s['saltDissolvedKgM2']/s['waterLiquidKgM2']/.05844277;T=s['groundTempC']+273.15
    if name=='olympus':
        test(d['sites'][name]['status']=='out_of_domain');test('mu_lab_mPa_s' not in d['sites'][name]);continue
    ix=.25 if name=='valles' else .15; jx=.3 if name=='valles' else .2
    table={(r[0],r[1]):r[3] for r in obs['primaryA']['rows']}
    f=(m-ix)/(jx-ix);g=(1/T-1/283.15)/(1/293.15-1/283.15)
    eta=math.prod(table[T0,m0]**(ft*fm) for T0,ft in [(283.15,1-g),(293.15,g)] for m0,fm in [(ix,1-f),(jx,f)])
    close(eta,d['sites'][name]['mu_lab_mPa_s'],2e-15)
    close(s['airPressurePa'],d['sites'][name]['air_Pa'],0.)
out={'checks':n,'worst':worst}
(HERE/'verification.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
