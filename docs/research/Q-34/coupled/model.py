"""One hypothetical finite rigid pore receiver. No live model edits."""
from pathlib import Path
import math,json,sys,importlib.util
from scipy.optimize import brentq
base=Path(__file__).resolve().parents[2]
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,path); m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
diss=module('q32d',base/'Q-32/dissolution/model.py')
phase=module('q32p',base/'Q-32/phase-ledger/phase.py')
R=8.31446261815324; MW=.05844277; CV=29.; CVD=29.; AL=1000.; PC=1000.; V0=.005
def mix(w,s,t,freeze):
    if not freeze or w==0 or t>=0: i=0.
    else:
        f=phase.wt(t)
        i=max(0.,w-s*(1-f)/f)
    return i, (w-i)/1000+i/917+s/2160
def experiment(site, Trock=-8., freeze=True, rate=.001, G=0., dt=5., hours=1.,
               topology='coat', connected=True, donor=True, heat=-20000., cold_multiplier=1., y=None):
    W=site['w'] if donor else 0.; S=site['s'] if donor else 0.; sc=S/W if W else 0.
    td=2.415 if site['input']['p0']<14000 else .353
    if y is None: y=.8473013352655681 if site['input']['p0']<14000 else .8568554836267864
    p0=site['input']['p0']; C=30000.; N=p0*V0/(R*(273.15+Trock)); C0=N*y; I0=N*(1-y)
    # e_g is relative to reference gas at 273.15 K; e_a relative to same gas reference plus conditional solution internal energy.
    # pressure work at inlet and capillary surface-energy release enter total U; vent takes h_g.
    w=0.; D=0.; vgC=0.; vgI=0.; E0=C*Trock+N*CV*Trock; E=E0
    pressure_input=surface_input=vent_h=comp_work=0.; hdon=(phase.C_W+sc*phase.C_S)*td
    vin=1/1000+sc/2160
    def state(w,D,gc,gi,E):
        s=w*sc; g=C0-gc-D; n=I0-gi
        if min(g,n,D,w)<-1e-10:raise ValueError('negative inventory')
        def u(t):
            i,v=mix(w,s,t,freeze)
            return phase.enthalpy(w,s,i,t,C)+(g+n)*CV*t+D*(CVD*t+heat)
        # actual t may slightly exceed maximum initial warm donor if mechanical energy heats it.
        t=brentq(lambda t:u(t)-E,-15.,10.,xtol=1e-10)
        i,v=mix(w,s,t,freeze); V=V0-v
        if V<=0:raise ValueError('gas volume')
        pgC=g*R*(273.15+t)/V; pgI=n*R*(273.15+t)/V
        return dict(t=t,w=w,s=s,ice=i,liquid=w-i,V=V,g=g,n=n,D=D,pC=pgC,pI=pgI,p=pgC+pgI,U=u(t))
    def ratio(a):
        f=a['ice']/917/V0
        if topology=='coat':return max(0.,1-f)**2
        if topology=='parallel':return max(0.,1-f)
        if topology=='neck':return max(0.,1-f/.01)**2
        if topology=='none':return 1.
        raise ValueError('topology')
    max_ledger=0.; steps=int(round(hours*3600/dt)); elapsed=0.
    initial=state(w,D,vgC,vgI,E)
    for _ in range(steps):
        a=state(w,D,vgC,vgI,E)
        # finite liquid inlet, horizontal fixed nominal mean from Q28 (not transient Q28 front).
        flow=site['q26_water_1h']/3600*ratio(a)*max(0.,(p0+PC-a['p'])/PC) if connected else 0.
        inc=min(W-w,dt*flow)
        # retain at least 1% gas volume for model validity (no disappearance/singular pressure)
        inc=min(inc,max(0.,(a['V']-.01*V0)/(1/917+sc/2160)))
        w+=inc; pressure_input+=p0*inc*vin; surface_input+=PC*inc*vin
        E+=inc*(hdon+(p0+PC)*vin)
        b=state(w,D,vgC,vgI,E)
        comp_work+=.5*(a['p']+b['p'])*(a['V']-b['V']) # internal diagnostic, NOT added again
        # outgoing-only gas check-valve; finite available gas. no flow beyond ambient equilibrium.
        if connected and G>0 and b['p']>p0:
            tot=b['g']+b['n']; tk=b['t']+273.15
            out=min(tot, G*(b['p']**2-p0**2)/(R*tk)*dt, (b['p']-p0)*b['V']/(R*tk))
            vgC+=out*b['g']/tot;vgI+=out*b['n']/tot
            h=out*(CV*b['t']+R*tk);vent_h+=h;E-=h
        q=state(w,D,vgC,vgI,E)
        if connected and rate>0 and q['liquid']>0:
            m=q['s']/q['liquid']/MW
            if m>3:raise ValueError('outside concentration support')
            # Henry empirically supported warm only; cold value explicitly hypothetical extrapolation scenario.
            H=diss.henry(max(273.15,q['t']+273.15),m)*(cold_multiplier if q['t']<0 else 1.)
            B=H*R*(q['t']+273.15)*q['liquid']/q['V']
            eq=(C0-vgC)*B/(1+B)
            D+=(eq-D)*(-math.expm1(-rate*dt))
        b=state(w,D,vgC,vgI,E);elapsed+=dt
        max_ledger=max(max_ledger,abs(E-b['U']))
    a=state(w,D,vgC,vgI,E)
    return {**a,'remaining_water':W-w,'remaining_salt':S-w*sc,'vent_CO2':vgC,'vent_inert':vgI,'C0':C0,'I0':I0,
      'water_residual':W-(W-w+a['ice']+a['liquid']),'salt_residual':S-(S-w*sc+a['s']),
      'carbon_residual':C0-a['g']-D-vgC,'inert_residual':I0-a['n']-vgI,
      'energy_residual_J':E0+W*hdon+pressure_input+surface_input-(a['U']+(W-w)*hdon+vent_h),
      'max_thermal_root_residual_J':max_ledger,'capillary_release_J':surface_input,'inlet_pressure_work_J':pressure_input,
      'internal_compression_work_diagnostic_J':comp_work,'exported_vent_enthalpy_J':vent_h,'elapsed_s':elapsed,
      'dissolution_internal_energy_J':D*heat}
