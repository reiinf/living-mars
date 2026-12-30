"""Finite delivered heat -> energetically melted aliquot -> actual Q69 source/Q58 route.
Lumped isolated ice+substrate; no inferred weather or physical runoff prediction."""
from pathlib import Path
import math,sys,importlib.util,time
from dataclasses import dataclass
import numpy as np
HERE=Path(__file__).resolve().parent
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
q69=load('q74_q69',HERE.parent/'Q-69/model.py')
q51=load('q74_q51',HERE.parent/'Q-51/model.py')
q48=q69.q48;q52=q69.q52;RHO=q48.RHO;G=q48.G;TM=q51.tm;HI=q51.HI;HL=q51.HL;LAT=q51.LAT
@dataclass(frozen=True)
class Ice:
    cell:int
    bed_m:float # normalized q48 relative elevation datum
    area_m2:float
    mass_kg:float
    capacity_JK:float
    initial_K:float
    threshold_kg:float=1.
    def __post_init__(self):
        if type(self.cell)!=int or self.cell<0 or not all(math.isfinite(x) for x in vars(self).values()) or min(self.area_m2,self.capacity_JK)<=0 or min(self.mass_kg,self.threshold_kg)<0 or not 155<=self.initial_K<TM or self.area_m2<1e-9 or max(abs(self.bed_m),self.area_m2,self.mass_kg,self.capacity_JK,self.threshold_kg)>1e12:raise ValueError('finite ice geometry')
@dataclass(frozen=True)
class Power:
    start_s:float
    end_s:float
    watts:float
    def __post_init__(self):
        if not all(math.isfinite(x) for x in (self.start_s,self.end_s,self.watts)) or not 0<=self.start_s<self.end_s or not 0<=self.watts<=1e12:raise ValueError('finite delivered heat schedule')

class Packet:
    """Water+substrate equilibrium with source liquid-column potential included.
    E = Q51 water enthalpy + substrate sensible (Tm reference) + source
    relative liquid-depth potential; gravitational base datum separately.
    Ice supported at source bed datum: phase displacement lifting liquid is
    explicitly paid from heat budget. No conduction or actual terrain coupling."""
    def __init__(self,ice,g=G):
        if not math.isfinite(g) or g<=0:raise ValueError('gravity')
        self.ice=ice;self.g=g;self.M=ice.mass_kg;self.E=self.M*float(q51.enthalpy(ice.initial_K))+ice.capacity_JK*(ice.initial_K-TM)
    def hydro(self,Mliquid):return .5*self.g*Mliquid*Mliquid/(RHO*self.ice.area_m2)
    def state(self):
        M=self.M;C=self.ice.capacity_JK;E=self.E
        if not all(math.isfinite(x) for x in (M,E)) or M<0:raise ValueError('finite packet state')
        lo=M*float(q51.HICE[0])+C*(155.-TM);hi=M*float(q51.HLIQ[-1])+C*(310.-TM)+self.hydro(M)
        if E<lo-1e-8 or E>hi+1e-8:raise ValueError('packet thermal bracket')
        eice=M*HI;eliq=M*HL+self.hydro(M)
        if M==0:
            T=TM+E/C;L=0.;h=0.
        elif E<eice:
            curve=M*q51.HICE+C*(q51.TICE-TM);T=float(np.interp(E,curve,q51.TICE));L=0.;h=float(q51.enthalpy(T))
        elif E<=eliq:
            # E-eice = LAT*L + g L²/(2 rho A); stable positive root.
            z=max(0.,E-eice);a=.5*self.g/(RHO*self.ice.area_m2);L=min(M,2*z/(LAT+math.sqrt(LAT*LAT+4*a*z)));T=TM;h=HL
        else:
            curve=M*q51.HLIQ+C*(q51.TLIQ-TM);T=float(np.interp(E-self.hydro(M),curve,q51.TLIQ));L=M;h=float(np.interp(T,q51.TLIQ,q51.HLIQ))
        Mt=M-L;thermal=Mt*float(np.interp(T,q51.TICE,q51.HICE)) + L*h + C*(T-TM)
        potential=self.hydro(L)
        if abs(thermal+potential-E)>1e-7+1e-12*max(1.,abs(E)):raise AssertionError('packet energy inverse')
        return dict(T_K=T,ice_kg=Mt,liquid_kg=L,water_kg=M,thermal_J=thermal,hydro_J=potential,energy_J=E,liquid_h_Jkg=h if L>0 else None)
    def heat(self,request,bank):
        if not all(math.isfinite(x) and x>=0 for x in (request,bank)):raise ValueError('heat stock/request')
        a=self.state();cap=self.M*float(q51.HLIQ[-1])+self.ice.capacity_JK*(310.-TM)+self.hydro(self.M)
        limit=min(request,bank,max(0.,cap-self.E));old=self.E;new=old+limit
        if new-old>limit:new=float(np.nextafter(new,old))
        accepted=new-old
        if accepted<0 or accepted>limit:raise AssertionError('represented heat debit')
        self.E=new;b=self.state()
        return accepted,b['hydro_J']-a['hydro_J']
    def release(self,g,v,enabled):
        """Actual Q69 capped gravity injection. Remove thermal energy and mass
        ONLY for accepted represented donor debit, carry liquid enthalpy."""
        a=self.state();L=a['liquid_kg'];vol=L/RHO
        if vol*RHO>L:vol=float(np.nextafter(vol,0.))
        if not enabled or L<self.ice.threshold_kg or L<=0.:
            return dict(status='sealed' if not enabled else 'below liquid threshold',debit_kg=0.,credit_kg=0.,carried_J=0.,diss_J=0.,hydro_release_J=0.)
        d=q69.Donor(self.ice.cell,self.ice.bed_m,self.ice.area_m2,vol)
        remaining,r=q69.inject(g,v,d,vol,vol);dm=r['debit_m3']*RHO
        if dm>L+1e-12*max(1.,L):raise AssertionError('unmelted water debit')
        # Last-bit m3->kg conversion differences remain at measured mass residual.
        carried=dm*a['liquid_h_Jkg'];hydro=a['hydro_J']-self.hydro(L-dm)
        self.M-=dm;self.E-=carried+hydro
        if self.M<0:raise AssertionError('negative remaining water')
        b=self.state()
        if abs(b['T_K']-a['T_K'])>1e-7:raise AssertionError('release changed packet temperature')
        return dict(status='flow' if dm>0 else 'head blocked',debit_kg=dm,credit_kg=r['credit_m3']*RHO,carried_J=carried,diss_J=self.g*RHO*r['source_diss_m4'],hydro_release_J=hydro,head_before_m=r['D_m'],head_after_m=r['head_after_m'])

class MeltRouting(q69.Routing):
    """Reuse Q69 validated native grid/faces, actual injection and exact dynamic
    head rule. Thermal event boundaries then one-way hydro routing."""
    def __init__(self,g,initial,ice,p=q48.Friction()):
        super().__init__(g,initial,(),p);self.ice=ice
        if not isinstance(ice,Ice) or ice.cell>=len(self._v0) or not self._g.valid.ravel()[ice.cell]:raise ValueError('ice cell')
    def simulate(self,powers,heat_bank_J,*,duration_s=3600.,thermal_dt_s=60.,route_dt_s=.46875,mode='dynamic',enabled=True,mask=None,record=6):
        if mode not in ('dynamic','full','static-negative-control') or type(enabled)!=bool or not all(math.isfinite(x) for x in (heat_bank_J,duration_s,thermal_dt_s,route_dt_s)) or not 0<=heat_bank_J<=1e15 or not 0<=duration_s<=1e8 or min(thermal_dt_s,route_dt_s)<=0 or duration_s/min(thermal_dt_s,route_dt_s)>1e6 or type(record)!=int or not 0<record<=1000:raise ValueError('time/heat bank')
        ps=tuple(powers)
        if len(ps)>10000 or any(not isinstance(x,Power) or x.end_s>duration_s for x in ps) or any(y.start_s<x.end_s for x,y in zip(ps,ps[1:])):raise ValueError('nonoverlap ordered power schedule')
        g=self._g;v=self._v0.copy();m=np.ones(v.shape,bool) if mask is None else np.asarray(mask,dtype=bool).ravel().copy()
        if m.shape!=v.shape:raise ValueError('mask')
        packet=Packet(self.ice,self.p.g);a0=packet.state();bank=heat_bank_J;carried=srcD=heatHydro=delivered=debit=credit=heatRequested=0.;acc=np.zeros(3);rows=[];events=[];history=[];t=0.;step=0;faceVisits=0;H=q52.maxwet(g,v);upper=H;rebuilds=0
        # Thermal boundaries exact and include every power change. Record grid
        # snapshots independently; recording must not generate thermal releases.
        times=[min(duration_s,j*thermal_dt_s) for j in range(1,math.ceil(duration_s/thermal_dt_s)+1)]
        thermal=set(times+[x for p in ps for x in (p.start_s,p.end_s) if x>0]);targets=sorted({0.,duration_s,*thermal,*np.linspace(0,duration_s,record+1).tolist()})
        def build():
            if mode=='full':return self._full
            return [tuple(x[z<=upper+1e-8] for x in c) for c,z in zip(self._full,self._threshold)]
        colors=build();active=sum(len(c[0]) for c in colors);fullCount=sum(len(c[0]) for c in self._full)
        initialFaces=active;histTime=0.;lastThermal=0.;initialM=self.ice.mass_kg+float(v.sum())*RHO
        def mech(st):return self.p.g*self.ice.bed_m*st['water_kg']+st['hydro_J']+self.p.g*RHO*q48.state_energy(g,v)
        M0=mech(a0);T0=a0['thermal_J'];E0=M0+T0+bank;clock=time.perf_counter()
        def requested(a,b):return math.fsum(p.watts*max(0.,min(p.end_s,b)-max(p.start_s,a)) for p in ps)
        def row():
            st=packet.state();maxh=q52.maxwet(g,v)
            if mode!='static-negative-control' and maxh>upper+1e-8:raise AssertionError('dynamic certificate')
            mechResidual=mech(st)+srcD+self.p.g*RHO*acc[0]-M0-heatHydro
            thermResidual=st['thermal_J']+carried+heatHydro-T0-delivered
            combined=mech(st)+st['thermal_J']+carried+srcD+self.p.g*RHO*acc[0]+bank-E0
            rows.append(dict(time_s=t,**st,grid_water_kg=float(v.sum())*RHO,global_water_residual_kg=packet.M+float(v.sum())*RHO-initialM,heat_requested_J=heatRequested,heat_delivered_J=delivered,remaining_heat_bank_J=bank,heat_to_source_hydro_J=heatHydro,carried_liquid_enthalpy_J=carried,source_release_diss_J=srcD,face_diss_J=float(self.p.g*RHO*acc[0]),mechanical_residual_J=mechResidual,thermal_residual_J=thermResidual,total_with_bank_residual_J=combined,debit_kg=debit,credit_kg=credit,outside_kg=float(v[~m].sum())*RHO,wet_cells=int(np.count_nonzero(v)),retained_faces=active,max_wet_head_m=maxh if math.isfinite(maxh) else None))
        row()
        history.append(dict(time_s=0.,bound_m=upper if math.isfinite(upper) else None,retained_faces=active))
        for target in targets[1:]:
            while t<target:
                dt=min(route_dt_s,target-t)
                for a,b,d,w in (colors if step%2==0 else colors[::-1]):self._native(v,g.z,g.area,a,b,d,w,len(a),dt,self.p.nu,self.p.n,self.p.g,acc)
                faceVisits+=active;nt=target if dt==target-t else t+dt
                if nt<=t or step>=1000000+len(targets):raise ValueError('time stagnation/step cap')
                t=nt;step+=1
            if target in thermal:
                req=requested(lastThermal,target);lastThermal=target;heatRequested+=req
                got,deltaHydro=packet.heat(req,bank);bank-=got;delivered+=got;heatHydro+=deltaHydro
                r=packet.release(g,v,enabled);carried+=r['carried_J'];srcD+=r['diss_J'];debit+=r['debit_kg'];credit+=r['credit_kg']
                H=q52.maxwet(g,v)
                if H>upper and mode in ('dynamic','full'):
                    upper=H
                    if mode=='dynamic':
                        old=active;colors=build();active=sum(len(c[0])for c in colors);rebuilds+=1;history.append(dict(time_s=t,bound_m=upper,retained_faces=active,new_faces=active-old))
                events.append(dict(time_s=t,heat_requested_J=req,heat_delivered_J=got,**r))
            if target in np.linspace(0,duration_s,record+1) or target==duration_s:row()
        return dict(final=v.reshape(g.shape),rows=rows,events=events,face_history=history,mode=mode,seconds=time.perf_counter()-clock,steps=step,full_faces=fullCount,initial_retained_faces=initialFaces,rebuild_count=rebuilds,face_visits=faceVisits,transfers=int(acc[2]),max_water_residual_kg=max(abs(r['global_water_residual_kg'])for r in rows),max_thermal_residual_J=max(abs(r['thermal_residual_J'])for r in rows),max_mechanical_residual_J=max(abs(r['mechanical_residual_J'])for r in rows),max_total_residual_J=max(abs(r['total_with_bank_residual_J'])for r in rows))
