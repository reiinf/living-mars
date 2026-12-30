"""Independent primitive EOS/energy ledger plus exact limiting controls. No model re-use in oracle."""
import json,math
from pathlib import Path
from run import *

def oracle(nodes):
    nC=nI=w=s=E=maxE=maxp=maxphase=0.
    for a in nodes:
        t=a['T']-273.15;T=a['T'];W=a['w'];S=a['s'];D=a['D'];c=a['c'];i=a['i'];v=a['v']
        x=-t;f=(1.78*x-.0442*x*x+.000557*x*x*x)/100
        ice=max(0.,W-S*(1-f)/f) if t<0 and W>0 and S>0 else 0.
        liq=W-ice;cond=liq/1000+ice/917+S/2160;lv=liq/1000+S/2160;Vg=a['V']-cond
        U=(a['C']+4180*liq+2100*ice+850*S+29*D)*t-334000*ice-20000*D
        Ug=(29*(c+i)+1410*v)*t+(2501000.-8.31446261815324/.01801528*273.15)*v
        Us=-a['Pc']*lv
        ps=[8.31446261815324*T*c/Vg,8.31446261815324*T*i/Vg,8.31446261815324/.01801528*T*v/Vg]
        maxp=max(maxp,abs(sum(ps)-a['p']),*(abs(p-a[k]) for p,k in zip(ps,('pc','pi','pv'))));maxphase=max(maxphase,abs(ice-a['ice']),abs(liq-a['liquid']),abs(Vg-a['Vg']))
        maxE=max(maxE,abs(U-a['thermal']),abs(Ug-a['gas_U']),abs(Us-a['surface_U']),abs(U+Ug+Us-a['E']))
        nC+=c+D;nI+=i;w+=W+v;s+=S;E+=U+Ug+Us
        assert min(c,i,v,W,S,D)>=0 and Vg>=.01*a['V']
        if S:assert liq>0 and S/liq/.05844277<=3+1e-10
    return [nC,nI,w,s,E],(maxE,maxp,maxphase)

def tests():
    r=json.loads((Path(__file__).parent/'results.json').read_text());count=0;maxledger=[0.]*5;maxoracle=[0.]*5;maxEOS=[0.]*3;maxCross=0.;maxRe=maxEntry=0.
    for group in ('sealed','open','vent','long','controls'):
        for a in r[group].values():
            b,e=oracle(a['initial']);c,f=oracle(a['final']);maxEOS=[max(x,y,z) for x,y,z in zip(maxEOS,e,f)];maxoracle=[max(x,abs(y-z)) for x,y,z in zip(maxoracle,b,c)];maxledger=[max(x,y) for x,y in zip(maxledger,a['max_total_residual'])];maxCross=max(maxCross,a['max_cross_phase']);maxRe=max(maxRe,a['max_Re_nominal']);maxEntry=max(maxEntry,a['max_entry_length_ratio']);count+=1
    assert maxEOS[0]<1e-6 and maxEOS[1]<1e-7 and maxEOS[2]<1e-10 and maxoracle[4]<1e-6 and max(maxoracle[:4])<1e-11 and maxCross<1e-8
    eq=r['controls']['equal'];iso=r['controls']['isolated'];assert eq['gross_liquid_kg']<1e-10 and eq['gross_gas_mol']<1e-12 and iso['initial']==iso['final']
    for k in ('sealed','open','vent'):
        assert r[k]['30.0-fg']['gross_liquid_kg']>r[k]['15.0-fg']['gross_liquid_kg']>r[k]['7.5-fg']['gross_liquid_kg']>r[k]['3.75-fg']['gross_liquid_kg']
        errors=[abs(r[k][str(dt)+'-fg']['gross_liquid_kg']-r[k][str(dt)+'-rg']['gross_liquid_kg']) for dt in (30.,15.,7.5,3.75)];assert all(a>b for a,b in zip(errors,errors[1:]))
    assert all(r['long'][m]['full_requested_horizon'] for m in ('sealed','open','vent')) and r['long']['sealed']['final'][0]['w']==0
    # Independent one-step liquid Poiseuille and pressure-enthalpy oracle (isothermal initial phase dry ice-free).
    a=make('a',.005,1000.,.5,.025,.001,271.,12000.,1000.,200.,300.)
    b=make('b',.005,1000.,.2,.01,.0004,271.,12000.,1000.,200.,500.)
    tube=hyd.Tube(0,1,.00025,.05,.002,count=30);dt=15.
    out,m,diag=liquid_step([a,b],[tube],dt,(0,1));x=m[0];assert x['src']==0 and x['dst']==1 and x['driving_Pa']>0
    G=30*math.pi*.00025**4/(8*.002*.05);dV=G*(500-300)*dt;dw=dV/(.001+(.025/.5)/2160)
    t=271.-273.15;U=dw*((4180+850*.05+29*.002)*t-20000*.002);h=U+(13200-300)*dV
    liqerr=[abs(x['volume_m3']-dV),abs(x['water_kg']-dw),abs(x['energy_J']-U),abs(x['total_enthalpy_J']-h),abs(out[0].E-a.E+h),abs(out[1].E-b.E-h)]
    assert max(liqerr)<1e-8
    aa=replace(a,Pc=500.);aa=replace(aa,E=sum(aa.energy(t)));bb=replace(b,Pc=300.);bb=replace(bb,E=sum(bb.energy(t)));_,m,_=liquid_step([aa,bb],[tube],dt,(0,1));assert m[0]['src']==1
    # Gas-only direct analytic one-step molar Darcy and enthalpy flux.
    g1=make('g1',.005,0.,0.,0.,0.,271.,12000.,1000.,200.);g2=make('g2',.005,0.,0.,0.,0.,271.,10000.,1000.,200.)
    y,m=gas_step([g1,g2],[GasEdge(0,1,1e-9)],10.);x=m[0];dn=10*1e-9*(13200**2-11200**2)/(2*8.31446261815324*271.)
    ratio=dn/(g1.c+g1.i+g1.v/.01801528);ec=(29*(271.-273.15)+8.31446261815324*271.)*(g1.c+g1.i)*ratio+(2501000.-8.31446261815324/.01801528*273.15+1410*(271.-273.15)+8.31446261815324/.01801528*271.)*g1.v*ratio
    gaserr=[abs(x['c']-g1.c*ratio),abs(x['i']-g1.i*ratio),abs(x['v']-g1.v*ratio),abs(x['E']-ec),abs(y[0].E-g1.E+ec),abs(y[1].E-g2.E-ec)];assert max(gaserr)<1e-10
    # Star pressure limit: each single edge is allowed at dt6 but aggregate donor derivative rejects.
    recipients=[replace(g2,name=f'r{i}') for i in range(3)];star=[g1]+recipients;edges=[GasEdge(0,j,1e-8) for j in (1,2,3)]
    for e in edges:gas_step(star,[e],6.)
    rejected=[]
    try:gas_step(star,edges,6.)
    except ValueError as e:assert 'aggregate' in str(e);rejected.append('gas-star-dt')
    s,m=gas_step(star,edges,4.);z,_=gas_step(star,edges[::-1],4.)
    ordererr=max(abs(a.E-b.E) for a,b in zip(s,z));assert ordererr<1e-12 and all(abs(s[1].c-a.c)<1e-14 for a in s[2:])
    # Independent QA K2,2 counterexample: original isothermal guard permitted reversal.
    k=[make(f'k{j}',.005,0.,0.,0.,0.,271.,12000. if j<2 else 10000.,0.,0.) for j in range(4)]
    ke=[GasEdge(a,b,1e-8) for a in range(2) for b in range(2,4)]
    try:gas_step(k,ke,11.13636)
    except ValueError:rejected.append('gas-K22-dt')
    else:raise AssertionError('K22 overshoot accepted')
    k22=[]
    for dt in (2.,1.,.5):
        y=k
        for _ in range(round(10./dt)):y,_=gas_step(y,ke,dt)
        p=[n.state()['p'] for n in y];assert p[0]>=p[2] and p[1]>=p[3];k22.append(dict(dt=dt,pressure=p))
    assert abs(k22[1]['pressure'][0]-k22[2]['pressure'][0])<abs(k22[0]['pressure'][0]-k22[1]['pressure'][0])
    # Signed local phase transitions at constant closed U, finite gas and condensed stores.
    u=make('take',.005,1000.,.5,.025,0.,271.,12000.,1000.,100.,300.,.001,.001)
    v=make('release',.005,1000.,.5,.025,.01,271.,12000.,1000.,1000.,300.,.001,.001)
    zz,qq=phase_step([u,v],10.);assert qq[0]['D']>0 and qq[0]['evap']>0 and qq[1]['D']<0 and qq[1]['evap']<0
    assert all(a.E==b.E for a,b in zip([u,v],zz))
    stiff=[]
    for C in (1.,1000.):
        wet=make('wet',.005,C,.005,.0002,0.,273.,9000.,1000.,0.,0.,1.,0.,.95)
        try:phase_step([wet],10.)
        except ValueError as e:assert 'H2O' in str(e);rejected.append('phase-water-'+str(C))
        else:raise AssertionError('stiff water accepted')
        y,_,nstep,nretry=phase_interval([wet],10.);a=y[0].state();drive=phase_drives(y[0],a)[1];assert drive>=-1e-5 and total(y)==total([wet]);stiff.append(dict(C=C,water_drive_Pa=drive,T=a['T'],steps=nstep,retries=nretry))
    wet=make('wetC',.005,.01,.001,.00004,0.,273.,1000.,1000.,0.,0.,0.,1.,.95)
    try:phase_step([wet],10.)
    except ValueError as e:assert 'CO2' in str(e);rejected.append('phase-CO2')
    else:raise AssertionError('stiff C accepted')
    y,_,nstep,nretry=phase_interval([wet],10.);a=y[0].state();drive=phase_drives(y[0],a)[0];assert drive>=-1e-13 and total(y)==total([wet]);stiff.append(dict(C=.01,C_drive_mol=drive,T=a['T'],steps=nstep,retries=nretry))
    # Independent actuator and pressure/thermal domain controls.
    for tag in ('actuator','negative-p-liquid','empty-capacity','invalid-time','invalid-order','duplicate-name'):
        try:
            if tag=='actuator':pressure_work_piston(.005,271.,.03,29.,[.004],0.)
            elif tag=='negative-p-liquid':make('x',.005,1000.,.5,.025,.001,271.,100.,100.,100.,500.)
            elif tag=='empty-capacity':make('x',.005,0.,0.,0.,0.,271.,0.,0.,0.)
            elif tag=='invalid-time':gas_step(star,edges,float('nan'))
            elif tag=='invalid-order':run([g1,g2],[],[],1.,1.,('liquid','gas','no'))
            else:run([g1,g1],[],[],1.,1.)
        except ValueError:rejected.append(tag)
    assert len(rejected)==11
    p=r['piston']['256'];assert abs(p['compressed']['T']-p['analytic_T'])<2e-6 and abs(p['returned']['T']-271.)<1e-10 and p['max_residual']<1e-10
    return dict(records=count,max_primitive_E_pressure_phase_error=maxEOS,max_independent_ledger=maxoracle,max_runtime_ledger=maxledger,max_cross_phase=maxCross,max_Re_nominal=maxRe,max_entry_ratio=maxEntry,liquid_step_oracle_error=liqerr,gas_step_oracle_error=gaserr,star_order_energy_error=ordererr,K22_refinement=k22,signed_phase_control=qq,stiff_phase_refinement=stiff,rejected=rejected)
if __name__=='__main__':print(json.dumps(tests(),indent=2))
