"""Finite Q74 source + Q58 paired mobile liquid + receiving Q51 phase/heat.
Ice immobile; no actual rain/weather, substrate footprint or refreezing rate inferred."""
from pathlib import Path
import math,sys,importlib.util,time
import numpy as np
HERE=Path(__file__).resolve().parent
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m);return m
q74=load('q80_q74',HERE.parent/'Q-74/model.py')
q69=q74.q69;q51=q74.q51;q48=q74.q48;G=q74.G;RHO=q74.RHO;TM=q74.TM;HI=q74.HI;HL=q74.HL;LAT=q74.LAT
def hydro(L,A,g):return .5*g*L*L/(RHO*A)
def table_inverse(E,W,C,T,H):
    # Same piecewise Q51 interpolation as Q74 without building a 12001-element
    # curve per receiving cell: binary search in the monotonic combined energy.
    lo=0;hi=len(T)-1
    while hi-lo>1:
        j=(lo+hi)//2
        if W*H[j]+C*(T[j]-TM)<=E:lo=j
        else:hi=j
    a=W*H[lo]+C*(T[lo]-TM);b=W*H[hi]+C*(T[hi]-TM)
    return float(T[lo]+(T[hi]-T[lo])*min(1.,max(0.,(E-a)/(b-a))))
def phase(W,E,C,A,g=G):
    """E=Q51 water enthalpy+substrate sensible+liquid depth potential.
    Pure-water, instantaneous thermal equilibrium; ice supported at bed datum."""
    if not all(math.isfinite(x) for x in (W,E,C,A,g)) or W<0 or min(C,A,g)<=0:raise ValueError('finite receiving phase')
    lo=W*float(q51.HICE[0])+C*(155.-TM);hi=W*float(q51.HLIQ[-1])+C*(310.-TM)+hydro(W,A,g)
    if E<lo-1e-8 or E>hi+1e-8:raise ValueError('receiving energy outside Q51 bracket')
    eice=W*HI;eliq=W*HL+hydro(W,A,g)
    if W==0:T=TM+E/C;L=0.;h=0.
    elif E<eice:T=table_inverse(E,W,C,q51.TICE,q51.HICE);L=0.;h=0.
    elif E<=eliq:
        z=max(0.,E-eice);a=.5*g/(RHO*A);L=min(W,2*z/(LAT+math.sqrt(LAT*LAT+4*a*z)));T=TM;h=HL
    else:T=table_inverse(E-hydro(W,A,g),W,C,q51.TLIQ,q51.HLIQ);L=W;h=float(np.interp(T,q51.TLIQ,q51.HLIQ))
    ph=hydro(L,A,g);thermal=(W-L)*float(np.interp(T,q51.TICE,q51.HICE))+L*h+C*(T-TM)
    if abs(thermal+ph-E)>1e-7+1e-12*max(1.,abs(E)):raise AssertionError('receiving phase inverse')
    return T,L,h,ph,thermal

class ThermalRouting(q69.Routing):
    """Use actual native Q58 full face list; no pruning proof with phase change.
    Per color: Q58 frozen liquid volumes, actual signed debit -> mass & h_l;
    local receiving energy/phase solve before the next color. Ice immobile."""
    def __init__(self,g,ice,recipient_T,capacity,*,initial_ice=None,initial_liquid=None,p=q48.Friction()):
        self.ice=ice
        N=g.area.size
        def arr(x,name):
            a=np.broadcast_to(np.asarray(x,float),g.shape).ravel().copy()
            if not np.all(np.isfinite(a)):raise ValueError(name)
            return a
        T=arr(recipient_T,'recipient temperature');C=arr(capacity,'recipient capacity')
        ii=arr(0. if initial_ice is None else initial_ice,'initial ice')
        ll=arr(0. if initial_liquid is None else initial_liquid,'initial liquid')
        if not np.all((T>=155)&(T<=310)&(C>0)&(ii>=0)&(ll>=0)) or np.any((ii>0)&(T>TM)) or np.any((ll>0)&(T<TM)) or np.any((ii+ll)[~g.valid.ravel()]>0):raise ValueError('initial finite phase/geometry')
        if not isinstance(ice,q74.Ice) or ice.cell>=N or not g.valid.ravel()[ice.cell]:raise ValueError('source ice cell')
        super().__init__(g,ll.reshape(g.shape)/RHO,(),p)
        self._T0=T;self._C=C;self._W0=ii+ll
        self._E0=ii*np.interp(T,q51.TICE,q51.HICE)+ll*np.interp(T,q51.TLIQ,q51.HLIQ)+C*(T-TM)+.5*p.g*ll*ll/(RHO*g.area)
        self._L0=ll
        for a in (self._T0,self._C,self._W0,self._E0,self._L0):a.flags.writeable=False
    def simulate(self,powers,heat_bank_J,*,duration_s=3600.,thermal_dt_s=60.,route_dt_s=.46875,enabled=True,record=6):
        if type(enabled)!=bool or not all(math.isfinite(x) for x in (heat_bank_J,duration_s,thermal_dt_s,route_dt_s)) or not 0<=heat_bank_J<=1e15 or not 0<=duration_s<=1e8 or min(thermal_dt_s,route_dt_s)<=0 or duration_s/min(thermal_dt_s,route_dt_s)>1e6 or type(record)!=int or not 0<record<=1000:raise ValueError('time/finite heat bank')
        ps=tuple(powers)
        if len(ps)>10000 or any(not isinstance(x,q74.Power) or x.end_s>duration_s for x in ps) or any(y.start_s<x.end_s for x,y in zip(ps,ps[1:])):raise ValueError('nonoverlap power')
        g=self._g;p=self.p;C=self._C;A=g.area;W=self._W0.copy();E=self._E0.copy();T=self._T0.copy();L=self._L0.copy();v=L/RHO
        h=np.where(L>0,np.interp(T,q51.TLIQ,q51.HLIQ),0.);P=.5*p.g*L*L/(RHO*A)
        source=q74.Packet(self.ice,p.g);s0=source.state();bank=heat_bank_J
        heatHydro=phaseHydro=delivered=debit=credit=carried=srcD=faceD=kernelD=gross=0.;transferCount=0;step=0;t=0.;lastThermal=0.;rows=[];events=[]
        thermal=set([min(duration_s,j*thermal_dt_s) for j in range(1,math.ceil(duration_s/thermal_dt_s)+1)]+[x for f in ps for x in (f.start_s,f.end_s) if x>0])
        rec=set(np.linspace(0,duration_s,record+1).tolist());targets=sorted({0.,duration_s,*thermal,*rec})
        clock=time.perf_counter()
        def mechanical(st):return p.g*(self.ice.bed_m*st['water_kg']+float(np.dot(g.z,W)))+st['hydro_J']+float(np.sum(P))
        def thermalE(st):return st['thermal_J']+float(np.sum(E-P))
        M0=source.M+float(W.sum());mech0=mechanical(s0);thermal0=thermalE(s0);total0=mech0+thermal0+bank
        def equilibrate(i,tempL):
            nonlocal phaseHydro
            T[i],L[i],h[i],P[i],th=phase(float(W[i]),float(E[i]),float(C[i]),float(A[i]),p.g)
            phaseHydro+=P[i]-hydro(tempL,A[i],p.g)
            v[i]=L[i]/RHO
        def row():
            st=source.state()
            if not np.all(np.isfinite(W)&np.isfinite(L)&(W>=0)&(L>=0)&(L<=W+1e-12)):raise AssertionError('finite receiving stocks')
            rows.append(dict(time_s=t,source=st,grid_ice_kg=float(np.sum(W-L)),grid_liquid_kg=float(L.sum()),grid_total_kg=float(W.sum()),water_residual_kg=source.M+float(W.sum())-M0,heat_delivered_J=delivered,remaining_heat_bank_J=bank,source_heat_to_hydro_J=heatHydro,phase_hydro_change_J=phaseHydro,source_enthalpy_carried_J=carried,source_debit_kg=debit,source_credit_kg=credit,source_dissipated_J=srcD,face_dissipated_J=faceD,actual_Q58_face_dissipated_J=kernelD,gross_face_water_kg=gross,thermal_residual_J=thermalE(st)+heatHydro+phaseHydro-thermal0-delivered,mechanical_residual_J=mechanical(st)+srcD+faceD-mech0-heatHydro-phaseHydro,total_with_bank_residual_J=mechanical(st)+thermalE(st)+srcD+faceD+bank-total0,wet_cells=int(np.count_nonzero(L)),ice_cells=int(np.count_nonzero(W-L>0)),min_recipient_K=float(T.min()),max_recipient_K=float(T.max())))
        row()
        for target in targets[1:]:
            while t<target:
                dt=min(route_dt_s,target-t)
                for a,b,d,w in (self._full if step%2==0 else self._full[::-1]):
                    if not len(a):continue
                    va=v[a].copy();vb=v[b].copy();acc=np.zeros(3)
                    self._native(v,g.z,A,a,b,d,w,len(a),dt,p.nu,p.n,p.g,acc)
                    kernelD+=float(acc[0])*p.g*RHO
                    # Each color disjoint, infer actual signed debit from Q58
                    # resulting source volume. Credit the same kg; last-bit
                    # conversion differences audited against actual Q58 diss.
                    changed=np.flatnonzero((v[a]!=va)|(v[b]!=vb))
                    for k in changed:
                        i,j=int(a[k]),int(b[k]);oi,oj=float(va[k]),float(vb[k])
                        if v[i]<oi:s,r,oldv=i,j,oi
                        elif v[j]<oj:s,r,oldv=j,i,oj
                        else:raise AssertionError('credit without debit')
                        dm=(oldv-float(v[s]))*RHO
                        if dm>L[s]+1e-12*max(1.,L[s]):raise AssertionError('immobile ice transport')
                        dm=min(dm,float(L[s]))
                        if dm<=0:raise AssertionError('nonpositive represented face debit')
                        ls,lr=float(L[s]),float(L[r]);ns=ls-dm;nr=lr+dm
                        hs=hydro(ls,A[s],p.g)-hydro(ns,A[s],p.g);hr=hydro(nr,A[r],p.g)-hydro(lr,A[r],p.g);en=dm*h[s]
                        D=p.g*(g.z[s]-g.z[r])*dm+hs-hr
                        if D < -1e-12*max(1.,abs(hs),abs(hr)):raise AssertionError('face energy increase')
                        W[s]-=dm;W[r]+=dm;E[s]-=en+hs;E[r]+=en+hr
                        faceD+=D;gross+=dm;transferCount+=1
                        equilibrate(s,ns);equilibrate(r,nr)
                nt=target if dt==target-t else t+dt
                if nt<=t or step>=1000000+len(targets):raise ValueError('stagnation')
                t=nt;step+=1
            if target in thermal:
                req=math.fsum(f.watts*max(0.,min(f.end_s,target)-max(f.start_s,lastThermal)) for f in ps);lastThermal=target
                got,delta=source.heat(req,bank);bank-=got;delivered+=got;heatHydro+=delta
                before=source.state();i=self.ice.cell;li=float(L[i]);r=source.release(g,v,enabled)
                dm=r['debit_kg']
                if dm>0:
                    hl=hydro(li+dm,A[i],p.g)-hydro(li,A[i],p.g)
                    W[i]+=dm;E[i]+=r['carried_J']+hl
                    phaseHydro+=source.state()['hydro_J']-(before['hydro_J']-r['hydro_release_J'])
                    equilibrate(i,li+dm)
                else:v[i]=li/RHO
                carried+=r['carried_J'];srcD+=r['diss_J'];debit+=dm;credit+=r['credit_kg']
                events.append(dict(time_s=t,heat_requested_J=req,heat_delivered_J=got,source_liquid_after_kg=source.state()['liquid_kg'],receiving_liquid_after_kg=float(L[i]),receiving_ice_after_kg=float(W[i]-L[i]),**r))
            if target in rec or target==duration_s:row()
        return dict(liquid=L.reshape(g.shape),ice=(W-L).reshape(g.shape),temperature=T.reshape(g.shape),energy=E.reshape(g.shape),rows=rows,events=events,seconds=time.perf_counter()-clock,steps=step,full_faces=sum(len(c[0])for c in self._full),transfers=transferCount,max_water_residual_kg=max(abs(r['water_residual_kg'])for r in rows),max_thermal_residual_J=max(abs(r['thermal_residual_J'])for r in rows),max_mechanical_residual_J=max(abs(r['mechanical_residual_J'])for r in rows),max_total_residual_J=max(abs(r['total_with_bank_residual_J'])for r in rows),max_face_diss_difference_J=max(abs(r['face_dissipated_J']-r['actual_Q58_face_dissipated_J'])for r in rows))
