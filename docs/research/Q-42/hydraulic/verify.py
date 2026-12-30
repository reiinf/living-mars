"""Independent physical and numerical checks; archived empirical negative transfer.
Ground truth: analytic Poiseuille, analytic sealed equilibrium, independent scipy IVP,
source Q26 primary table (one training material; three heldout). Not a Mars calibration.
"""
from model import *
from run import pair,thaw,vent
import json
from scipy.integrate import solve_ivp
HERE=Path(__file__).parent
r=json.loads((HERE/'results.json').read_text());checks=0
def check(x):
    global checks
    assert x;checks+=1

def empirical():
    raw=json.loads((HERE.parent.parent/'Q-26/sources/observations.json').read_text())
    rows=[(a[0],a[1]*1e-6,a[5],a[9]*1e-4) for a in raw['table1_rows'] if a[2]==10]
    # Straight cylindrical parallel bundle Ksat=phi*r²*rho*g/(8*mu).
    # One global r=alpha*d50 from B35 only; material-specific pores/tortuosity unknown.
    rho=1000.;g=9.81;mu=.001;_,d,phi,K=rows[0];alpha=math.sqrt(K*8*mu/(rho*g*phi))/d
    out=[]
    for i,(name,d,phi,obs) in enumerate(rows):
        pred=phi*(alpha*d)**2*rho*g/(8*mu)
        out.append(dict(material=name,partition='train' if i==0 else 'heldout',d_m=d,porosity=phi,observed_K_m_s=obs,predicted_K_m_s=pred,ratio=pred/obs))
    check(out[0]['material']=='B35');check(len(out)==4);check(abs(out[0]['ratio']-1)<1e-12);check(any(abs(x['ratio']-1)>.25 for x in out[1:]))
    return dict(alpha=alpha,rho=rho,g=g,mu=mu,rows=out,source_sha256=raw['source_pdf_sha256'])
if __name__=='__main__':
    v=r['cases']['vented'];z=v['curve']['0.0'];e=v['tubes'][0];C=math.pi*e['r']**4/(8*e['mu']*e['L']);vkg=.001+.01/2160
    expected=C*4000*900/vkg;actual=v['curve']['0.25']['water_by_cell_kg'][1]-.5
    check(abs(actual-expected)<1e-12)
    for k,target in [('radius_half',1/16),('length_double',.5),('mu_double',.5)]:
        got=r['extra'][k]['curve']['0.25']['water_by_cell_kg'][1]-.5;check(abs(got/actual-target)<1e-10)
    for k in ('zero','cut'):
        c=r['cases'][k];check(all(x['water_by_cell_kg']==[1.5,.5] for x in c['curve'].values()));check(c['curve']['4.0']['dissipated_J']==0.)
    check(r['extra']['zero_g']['curve']['4.0']['water_by_cell_kg']==[1.5,.5])
    rho=1.01/vkg
    down=r['cases']['downhill']['curve']['0.25']['water_by_cell_kg'][1]-.5
    up=r['cases']['uphill']['curve']['0.25']['water_by_cell_kg'][1]-.5
    earth=r['extra']['earth']['curve']['0.25']['water_by_cell_kg'][1]-.5
    check(abs(down-C*rho*3.71*900/vkg)<1e-12);check(abs(up+down)<1e-12);check(abs(earth/down-9.81/3.71)<1e-12)
    cap=r['cases']['capillary'];cap_delta=cap['suctions_Pa'][1]-cap['suctions_Pa'][0]
    check(abs(cap['curve']['0.25']['water_by_cell_kg'][1]-.5-C*cap_delta*900/vkg)<1e-12)
    check(abs(cap['curve']['4.0']['dissipated_J']+cap['curve']['4.0']['cap_J']-cap['curve']['0.0']['cap_J'])<1e-9)
    # Equal liquid head with unequal gas pressure and suction, independent analytic sign.
    nodes=[make(1,.01,.001,2,.005,10000,z=1),make(.5,.005,.0005,2,.005,10000,z=0)]
    su=[rho*3.71,0.];gas=[vent(10000),vent(10000)];move=liquid_proposals(nodes,[Tube(0,1,.0004,.1,.0018)], [10000,10000],su,10)
    check(move[0]['volume_m3']<1e-18)
    # Sealed adiabatic finite-gas equilibrium and independent reduced ODE.
    s=r['cases']['sealed'];q=s['curve']['0.0'];v1,v2=q['void_m3'];p1,p2=q['pressure_Pa'];gam=1+R/29.;A=p1**(1/gam)*v1;B=p2**(1/gam)*v2
    xeq=(A*v2-B*v1)/(A+B)
    def dV(t,x):return [C*(p1*(v1/(v1+x[0]))**gam-p2*(v2/(v2-x[0]))**gam)]
    o=solve_ivp(dV,(0,14400),[0.],rtol=1e-12,atol=1e-15,dense_output=True)
    errors={}
    for label,case in {'15.0':s,**r['refinement']}.items():
        errors[label]={}
        for h in ('1.0','4.0'):
            x=(case['curve'][h]['water_by_cell_kg'][1]-.5)*vkg;target=float(o.sol(float(h)*3600)[0]);errors[label][h]=abs(x-target)
            check(0<=x<xeq)
    check(errors['7.5']['1.0']<errors['15.0']['1.0']<errors['30.0']['1.0']<errors['60.0']['1.0'])
    for h,vv in s['curve'].items():
        x=(vv['water_by_cell_kg'][1]-.5)*vkg
        check(abs(vv['pressure_Pa'][0]-p1*(v1/(v1+x))**gam)<1e-7)
        check(abs(vv['pressure_Pa'][1]-p2*(v2/(v2-x))**gam)<1e-7)
    # Independent reconstruct primitive energy+potentials, all case snapshots.
    maxe=0.;maxmass=0.;maxphase=0.;maxRe=0.
    for case in [*r['cases'].values(),*r['extra'].values(),*r['refinement'].values()]:
        q0=case['curve']['0.0'];n0=case['initial_nodes'];g0=case['initial_gases'];su=case['suctions_Pa'];ref=q0['combined_J'];g=9.81 if case is r['extra']['earth'] else 0. if case is r['extra']['zero_g'] else 3.71
        for vv in case['curve'].values():
            W,S,D=vv['water_by_cell_kg'],vv['salt_by_cell_kg'],vv['carbon_by_cell_mol'];ice,T=vv['ice'],vv['T_C']
            u=[(n['C']+4180*(w-i)+2100*i+850*a+29*c)*t-334000*i-20000*c for n,w,a,c,i,t in zip(n0,W,S,D,ice,T)]
            Ug=[ga['n']*ga['Cv']*t if ga['ambient_Pa'] is None else 0. for ga,t in zip(g0,vv['gas_T_K'])]
            cap=-sum(c*((w-i)/1000+a/2160 if w-i>1e-15 else 0.) for c,w,i,a in zip(su,W,ice,S))
            grav=g*sum(n['z']*(w+a) for n,w,a in zip(n0,W,S));energy=sum(u)+sum(Ug)+cap+grav+vv['vent_work_J']
            maxe=max(maxe,abs(energy-ref));maxphase=max(maxphase,*[abs(a-b) for a,b in zip(u,vv['energy_J'])]);maxmass=max(maxmass,abs(sum(W)-q0['w']),abs(sum(S)-q0['s']),abs(sum(D)-q0['D']))
            check(min(*W,*S,*D,*ice)>=0);check(all(i<=w+1e-12 for i,w in zip(ice,W)));check(min(vv['void_m3'])>0);check(vv['dissipated_J']>=0.)
        maxRe=max(maxRe,case['max_Re_nominal']);check(case['max_Re_nominal']<2000 and case['max_entry_length_ratio']<1)
    check(maxe<2e-6);check(maxmass<1e-10);check(maxphase<2e-6)
    for h,b in s['curve'].items():check(max(abs(a-c) for a,c in zip(b['water_by_cell_kg'],reversed(r['extra']['mirror']['curve'][h]['water_by_cell_kg'])))<1e-12)
    th=r['extra']['thaw'];check(th['curve']['0.25']['water_by_cell_kg'][2]==0 and max(th['curve']['0.25']['G'])==0);check(th['first_flow_s']==1395);check(th['curve']['4.0']['ice'][1]==0 and th['curve']['4.0']['water_by_cell_kg'][2]>0)
    # Invalid pressure/tube/NaN state, oversized sealed hydraulic step, laminar limit.
    bad=0
    for f in (lambda:Tube(0,1,-1,.1,.001),lambda:capillary_pressure(0),lambda:liquid_proposals(nodes,[Tube(0,1,.0004,.1,.0018)],[100,100],[200,0],1),lambda:liquid_proposals([replace(nodes[0],z=float('nan')),nodes[1]],[Tube(0,1,.0004,.1,.0018)],[10000,10000],[0,0],1),lambda:liquid_proposals(nodes,[Tube(0,1,.01,.001,.001)],[14000,10000],[0,0],1),lambda:step(nodes,[Tube(0,1,.0004,.1,.0018)],[Gas(14000*phase(nodes[0])['void']/(R*275),275),Gas(10000*phase(nodes[1])['void']/(R*275),275)],[0,0],10000)):
        try:f()
        except ValueError:bad+=1
    check(bad==6)
    result=dict(checks=checks,vented_oracle_water_kg=expected,vented_error_kg=abs(expected-actual),sealed_equilibrium_water_kg=xeq/vkg,sealed_ODE_error_m3=errors,independent_energy_J=maxe,independent_mass=maxmass,phase_root_J=maxphase,max_Re_nominal=maxRe,invalid_rejected=bad,empirical=empirical());result['checks']=checks
    (HERE/'verification.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print(result)
