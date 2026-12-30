"""Finite conditional Q34 receiver plus conservative one-dimensional solid, Q38."""
from pathlib import Path
import math, importlib.util
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve_banded
base=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('q34',base/'Q-34/coupled/model.py')
q=importlib.util.module_from_spec(spec);spec.loader.exec_module(q)
phase=q.phase; R=q.R; MW=q.MW; CV=q.CV; CVD=q.CVD; PC=q.PC; V0=q.V0
class Slab:
    def __init__(self,length,k,Cv,n,dt,T,contact=True,hface=math.inf,contact_fraction=1.):
        self.length=length;self.k=k;self.Cv=Cv;self.n=n;self.A=.02/length
        self.C=Cv*.02/n;self.t=np.full(n,T,dtype=float);self.initial=self.t.copy()
        dx=length/n;g=k*self.A/dx;gface=contact_fraction*self.A/(dx/(2*k)+1/hface) if contact else 0.
        diag=np.full(n,self.C+2*dt*g);diag[0]=self.C+dt*(g+gface);diag[-1]=self.C+dt*g
        if n==1:diag[0]=self.C+dt*gface
        M=np.zeros((3,n));M[1]=diag;M[0,1:]=-dt*g;M[2,:-1]=-dt*g
        v=np.zeros(n);v[0]=dt*gface
        self.M=M;self.response=solve_banded((1,1),M,v);self.contact=contact
        self.gface=gface;self.dt=dt
    def energy(self):return self.C*float(np.sum(self.t))
    def advance(self,u,E,solve):
        if not self.contact:return E,0.
        before=self.energy()
        free=solve_banded((1,1),self.M,self.C*self.t)
        gain0=self.C*float(np.sum(free))-before;gainT=self.C*float(np.sum(self.response))
        T=solve(lambda t:u(t)+gain0+gainT*t-E)
        self.t=free+self.response*T
        delta=self.energy()-before;flux=self.dt*self.gface*(T-self.t[0])
        return E-delta,abs(delta-flux)
def experiment(site,Trock=-8.,freeze=True,rate=.001,G=0.,dt=15.,hours=1.,
               topology='coat',connected=True,donor=True,heat=-20000.,cold_multiplier=1.,
               y=None,length=.1,k=.039,Cv=1.5e6,n=40,contact=True,instant=False,
               sample_hours=(1,4,24),hface=math.inf,contact_fraction=1.,hydraulic_scale=1.):
    W=site['w'] if donor else 0.; S=site['s'] if donor else 0.;sc=S/W if W else 0.
    td=2.415 if site['input']['p0']<14000 else .353
    if y is None:y=.8473013352655681 if site['input']['p0']<14000 else .8568554836267864
    p0=site['input']['p0'];N=p0*V0/(R*(273.15+Trock));C0=N*y;I0=N*(1-y)
    slab=Slab(length,k,Cv,n,dt,Trock,contact,hface,contact_fraction)
    w=D=vgC=vgI=0.;C=slab.C*n if instant else 0.
    E0=C*Trock+N*CV*Trock;E=E0;initial_solid=0. if instant else slab.energy()
    pressure_input=surface_input=vent_h=comp_work=0.; hdon=(phase.C_W+sc*phase.C_S)*td
    vin=1/1000+sc/2160
    def calc(t):
        i,v=q.mix(w,w*sc,t,freeze)
        return phase.enthalpy(w,w*sc,i,t,C)+(C0-vgC-D+I0-vgI)*CV*t+D*(CVD*t+heat)
    def solve(f):return brentq(f,-15.,10.,xtol=1e-10)
    def state():
        g=C0-vgC-D;ni=I0-vgI
        t=solve(lambda t:calc(t)-E);i,v=q.mix(w,w*sc,t,freeze);V=V0-v
        if min(g,ni,D,w)<-1e-10 or V<=0:raise ValueError('inventory')
        pc=g*R*(273.15+t)/V;pi=ni*R*(273.15+t)/V
        return dict(t=t,w=w,s=w*sc,ice=i,liquid=w-i,V=V,g=g,n=ni,D=D,pC=pc,pI=pi,p=pc+pi,U=calc(t))
    def ratio(a):
        f=a['ice']/917/V0
        if topology=='coat':return max(0.,1-f)**2
        if topology=='parallel':return max(0.,1-f)
        if topology=='neck':return max(0.,1-f/.01)**2
        if topology=='none':return 1.
        raise ValueError(topology)
    def snapshot(a):
        solid=0. if instant else slab.energy()
        return {**a,'remaining_water':W-w,'remaining_salt':S-w*sc,'vent_CO2':vgC,'vent_inert':vgI,'C0':C0,'I0':I0,
          'water_residual':W-(W-w+a['ice']+a['liquid']),'salt_residual':S-(S-w*sc+a['s']),
          'carbon_residual':C0-a['g']-D-vgC,'inert_residual':I0-a['n']-vgI,
          'energy_residual_J':E0+initial_solid+W*hdon+pressure_input+surface_input-(a['U']+solid+(W-w)*hdon+vent_h),
          'max_thermal_root_residual_J':max_ledger,'capillary_release_J':surface_input,'inlet_pressure_work_J':pressure_input,
          'internal_compression_work_diagnostic_J':comp_work,'exported_vent_enthalpy_J':vent_h,'elapsed_s':elapsed,
          'dissolution_internal_energy_J':D*heat,'solid_U':solid,'solid_initial_U':initial_solid,
          'solid_profile_C':([a['t']]*n if instant else slab.t.tolist()),'max_interface_ledger_J':max_flux_error,
          'total_inlet_water_enthalpy_J':w*hdon,'initial_fluid_U':E0}
    max_ledger=max_flux_error=elapsed=0.;curve={}
    steps=int(round(hours*3600/dt)); assert abs(steps*dt-hours*3600)<1e-5
    for j in range(steps):
        a=state()
        flow=hydraulic_scale*site['q26_water_1h']/3600*ratio(a)*max(0.,(p0+PC-a['p'])/PC) if connected else 0.
        inc=min(W-w,dt*flow,max(0.,(a['V']-.01*V0)/(1/917+sc/2160)))
        w+=inc;pressure_input+=p0*inc*vin;surface_input+=PC*inc*vin;E+=inc*(hdon+(p0+PC)*vin)
        b=state();comp_work+=.5*(a['p']+b['p'])*(a['V']-b['V'])
        if connected and G>0 and b['p']>p0:
            tot=b['g']+b['n'];tk=b['t']+273.15
            out=min(tot,G*(b['p']**2-p0**2)/(R*tk)*dt,(b['p']-p0)*b['V']/(R*tk))
            vgC+=out*b['g']/tot;vgI+=out*b['n']/tot
            h=out*(CV*b['t']+R*tk);vent_h+=h;E-=h
        qstate=state()
        if connected and rate>0 and qstate['liquid']>0:
            m=qstate['s']/qstate['liquid']/MW
            if m>3:raise ValueError('outside concentration support')
            H=q.diss.henry(max(273.15,qstate['t']+273.15),m)*(cold_multiplier if qstate['t']<0 else 1.)
            B=H*R*(qstate['t']+273.15)*qstate['liquid']/qstate['V']
            eq=(C0-vgC)*B/(1+B);D+=(eq-D)*(-math.expm1(-rate*dt))
        if not instant:
            E,res=slab.advance(calc,E,solve);max_flux_error=max(max_flux_error,res)
        a=state();elapsed=(j+1)*dt;max_ledger=max(max_ledger,abs(E-a['U']))
        if any(abs(elapsed-h*3600)<1e-6 for h in sample_hours):curve[str(elapsed/3600)]=snapshot(a)
    out=snapshot(state());out['curve']=curve;return out
