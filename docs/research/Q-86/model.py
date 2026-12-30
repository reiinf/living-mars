"""Finite local pure-water atmosphere over actual Q80/Q74/Q58 routing.
Rigid isolated gas volume, no atmospheric transport or inferred local humidity."""
from pathlib import Path
import math,sys,importlib.util,time
import numpy as np
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);x=importlib.util.module_from_spec(spec);sys.modules[spec.name]=x;spec.loader.exec_module(x);return x
q80=load('q86_q80',HERE.parent/'Q-80/model.py');q74=q80.q74;q69=q80.q69;q51=q80.q51;q48=q80.q48
G=q80.G;RHO=q80.RHO;TM=q80.TM;HI=q80.HI;HL=q80.HL;LAT=q80.LAT
PAR=q51.par;RV=PAR.Rv;RD=PAR.R;CVD=PAR.cp-RD;CVV=PAR.cpv-RV
UVTM=float(q51.th.phase_enthalpy(TM,'vapour',PAR))-RV*TM
def uv(T):return UVTM+CVV*(T-TM)
def psat(T):
    """Scalar actual Q45 Murphy–Koop expression with imported continuity offset.
    Verified against actual Q45 vector implementation; no refitted saturation."""
    if not 155-1e-10<=T<=310+1e-10:raise ValueError('saturation T bracket')
    if T<=TM:return math.exp(9.550426-5723.265/T+3.53068*math.log(T)-.00728332*T)
    l=54.842763-6763.22/T-4.210*math.log(T)+.000367*T+math.tanh(.0415*(T-218.8))*(53.878-1331.22/T-9.44523*math.log(T)+.014025*T)
    return math.exp(l+q51.th.LIQUID_LOG_OFFSET)
def satmass(T,Vg):return Vg*psat(T)/(RV*T)
def candidate(T,W,C,A,Vg,Md,g):
    v=min(W,satmass(T,Vg));c=W-v
    L=c if T>TM else 0.;I=c-L;h=float(np.interp(T,q51.TLIQ,q51.HLIQ)) if L else 0.
    H=(I*float(np.interp(T,q51.TICE,q51.HICE))+L*h+(C+Md*CVD)*(T-TM)+v*uv(T))
    P=q80.hydro(L,A,g);return H+P,v,I,L,h,P,H
def phase(W,E,C,A,Vg,Md,oldv,access,g=G):
    """Combined water+substrate+rigid gas U+liquid depth PE at common T.
    W includes gas vapor, pressure p_v=m_v Rv T/Vg. No gas displacement,
    no column pressure-work or double gravitational datum."""
    if not all(math.isfinite(x)for x in (W,E,C,A,Vg,Md,oldv,g)) or min(W,Vg,Md,oldv)<0 or min(C,A,g)<=0 or oldv>W or (Vg==0 and (Md!=0 or oldv!=0)) or (Vg>0 and Md<=0) or type(access) is not bool:raise ValueError('finite local gas/phase state')
    if not access or Vg==0:
        # Fixed vapor and dry gas have sensible storage but no mass exchange.
        T,L,h,P,H=q80.phase(W-oldv,E-oldv*UVTM,C+Md*CVD+oldv*CVV,A,g)
        return T,oldv,W-oldv-L,L,h,P,H+oldv*UVTM
    cv=C+Md*CVD
    # All-vapor unsaturated solution: analytic, valid only if available finite
    # stock does not exceed saturation at its actual energy temperature.
    Td=TM+(E-W*UVTM)/(cv+W*CVV)
    if 155<=Td<=310 and W<=satmass(Td,Vg):
        return Td,W,0.,0.,0.,0.,E
    vt=min(W,satmass(TM,Vg));c=W-vt;ei=c*HI+vt*UVTM;el=c*HL+vt*UVTM+q80.hydro(c,A,g)
    if ei<=E<=el and c>0:
        z=max(0.,E-ei);a=.5*g/(RHO*A);L=min(c,2*z/(LAT+math.sqrt(LAT*LAT+4*a*z)))
        P=q80.hydro(L,A,g);H=ei+L*LAT
        return TM,vt,c-L,L,HL if L>0 else 0.,P,H
    lo,hi=(155.,TM)if E<ei else(TM,310.)
    low=candidate(lo,W,C,A,Vg,Md,g)[0]
    # candidate(TM) selects ice by default; warm branch endpoint uses liquid.
    if lo==TM:low=el
    high=candidate(hi,W,C,A,Vg,Md,g)[0]
    if E<low-1e-7 or E>high+1e-7:raise ValueError('local gas equilibrium outside caloric bracket')
    warm=lo==TM
    def residual(t):
        if warm and t==TM:return el-E
        return candidate(t,W,C,A,Vg,Md,g)[0]-E
    if E<=low:T=lo
    elif E>=high:T=hi
    else:T=brentq(residual,lo,hi,xtol=1e-12,rtol=4*np.finfo(float).eps)
    if warm and T==TM:
        v=vt;I=0.;L=c;h=HL if L>0 else 0.;P=q80.hydro(L,A,g);H=el-P;Q=el
    else:Q,v,I,L,h,P,H=candidate(T,W,C,A,Vg,Md,g)
    if abs(Q-E)>2e-6+2e-12*max(1.,abs(E)):raise AssertionError('local gas energy inverse')
    return T,v,I,L,h,P,H

class AirRouting(q69.Routing):
    """Actual Q74 melt source; actual Q58 full mobile faces; local finite
    atmosphere equilibrium after each receiving face/pulse. Vapor/ice stay
    stationary horizontally; thermal/mechanical/dissipated banks closed."""
    def __init__(self,g,ice,T,C,volume_m3,dry_pressure_Pa,RH,*,access=True,initial_ice=None,initial_liquid=None,p=q48.Friction()):
        self.ice=ice
        def arr(x):return np.broadcast_to(np.asarray(x,float),g.shape).ravel().copy()
        t=arr(T);c=arr(C);vg=arr(volume_m3);pd=arr(dry_pressure_Pa);rh=arr(RH);ii=arr(0. if initial_ice is None else initial_ice);ll=arr(0. if initial_liquid is None else initial_liquid)
        if not all(np.all(np.isfinite(a)) for a in (t,c,vg,pd,rh,ii,ll)) or not np.all((t>=155)&(t<=310)&(c>0)&(vg>=0)&(pd>=0)&(rh>=0)&(rh<=1.2)&(ii>=0)&(ll>=0)) or np.any((ii>0)&(t>TM)) or np.any((ll>0)&(t<TM)) or np.any((vg>0)&(pd<=0)) or np.any((ii+ll)[~g.valid.ravel()]>0):raise ValueError('initial atmosphere/phase')
        md=pd*vg/(RD*t);vv=np.array([r*satmass(T,V)for T,V,r in zip(t,vg,rh)])
        ac=np.broadcast_to(np.asarray(access),g.shape).ravel().copy()
        if ac.dtype!=bool:raise ValueError('boolean access')
        ac&=g.valid.ravel()
        if not isinstance(ice,q74.Ice) or ice.cell>=len(t) or not g.valid.ravel()[ice.cell]:raise ValueError('source ice cell')
        super().__init__(g,ll.reshape(g.shape)/RHO,(),p)
        self._T0=t;self._C=c;self._Vg=vg;self._Md=md;self._W0=ii+ll+vv;self._L0=ll;self._I0=ii;self._V0=vv;self._access=ac
        self._E0=ii*np.interp(t,q51.TICE,q51.HICE)+ll*np.interp(t,q51.TLIQ,q51.HLIQ)+(c+md*CVD)*(t-TM)+vv*uv(t)+.5*p.g*ll*ll/(RHO*g.area)
        for a in (self._T0,self._C,self._Vg,self._Md,self._W0,self._E0,self._I0,self._L0,self._V0,self._access):a.flags.writeable=False
    def simulate(self,powers,heat_bank_J,*,duration_s=3600.,thermal_dt_s=60.,route_dt_s=.46875,enabled=True,record=6):
        if type(enabled)!=bool or not all(math.isfinite(x)for x in (heat_bank_J,duration_s,thermal_dt_s,route_dt_s)) or not 0<=heat_bank_J<=1e15 or not 0<=duration_s<=1e8 or min(thermal_dt_s,route_dt_s)<=0 or duration_s/min(thermal_dt_s,route_dt_s)>1e6 or type(record)!=int or not 0<record<=1000:raise ValueError('time/finite heat bank')
        ps=tuple(powers)
        if len(ps)>10000 or any(not isinstance(x,q74.Power) or x.end_s>duration_s for x in ps) or any(y.start_s<x.end_s for x,y in zip(ps,ps[1:])):raise ValueError('nonoverlap power')
        g=self._g;p=self.p;C=self._C;A=g.area;Vg=self._Vg;Md=self._Md;W=self._W0.copy();E=self._E0.copy();T=self._T0.copy();L=self._L0.copy();I=self._I0.copy();V=self._V0.copy();v=L/RHO
        h=np.where(L>0,np.interp(T,q51.TLIQ,q51.HLIQ),0.);P=.5*p.g*L*L/(RHO*A)
        source=q74.Packet(self.ice,p.g);s0=source.state();bank=heat_bank_J
        heatHydro=phaseHydro=delivered=debit=credit=carried=srcD=faceD=kernelD=gross=0.;transferCount=0;step=0;t=0.;lastThermal=0.;rows=[];events=[]
        vaporized=deposited=evapLiquid=sublIce=mixedVapor=0.
        thermal=set([min(duration_s,j*thermal_dt_s)for j in range(1,math.ceil(duration_s/thermal_dt_s)+1)]+[x for f in ps for x in (f.start_s,f.end_s)if x>0])
        rec=set(np.linspace(0,duration_s,record+1).tolist());targets=sorted({0.,duration_s,*thermal,*rec});clock=time.perf_counter()
        def mechanical(st):return p.g*(self.ice.bed_m*st['water_kg']+float(np.dot(g.z,W)))+st['hydro_J']+float(P.sum())
        def thermalE(st):return st['thermal_J']+float(np.sum(E-P))
        M0=source.M+float(W.sum());mech0=mechanical(s0);thermal0=thermalE(s0);total0=mech0+thermal0+bank;vap0=float(V.sum())
        def equilibrate(i,tempL):
            nonlocal phaseHydro,vaporized,deposited,evapLiquid,sublIce,mixedVapor
            prevV=float(V[i]);prevI=float(I[i])
            T[i],V[i],I[i],L[i],h[i],P[i],th=phase(float(W[i]),float(E[i]),float(C[i]),float(A[i]),float(Vg[i]),float(Md[i]),prevV,bool(self._access[i]),p.g)
            phaseHydro+=P[i]-q80.hydro(tempL,A[i],p.g);v[i]=L[i]/RHO
            dv=float(V[i])-prevV
            if dv>0:
                vaporized+=dv
                # Net vapor increase diagnostic only. If initial condensate is
                # mixed, or phase crosses, mechanism not resolved.
                if tempL>0 and prevI==0 and I[i]==0:evapLiquid+=dv
                elif prevI>0 and tempL==0 and L[i]==0:sublIce+=dv
                else:mixedVapor+=dv
            elif dv<0:deposited-=dv
        def row(stage='evolved'):
            st=source.state()
            if not np.all(np.isfinite(W)&np.isfinite(L)&np.isfinite(I)&np.isfinite(V)&(W>=0)&(L>=0)&(I>=0)&(V>=0)) or np.max(np.abs(W-(L+I+V)),initial=0)>1e-9:raise AssertionError('finite phase inventory')
            rh=[V[i]/satmass(float(T[i]),float(Vg[i]))for i in range(len(V))if Vg[i]>0]
            pv=[V[i]*RV*T[i]/Vg[i]for i in range(len(V))if Vg[i]>0];pd=[Md[i]*RD*T[i]/Vg[i]for i in range(len(V))if Vg[i]>0]
            sats=[abs(V[i]/satmass(float(T[i]),float(Vg[i]))-1.)for i in range(len(V))if Vg[i]>0 and self._access[i] and L[i]+I[i]>1e-10]
            rows.append(dict(time_s=t,stage=stage,source=st,grid_ice_kg=float(I.sum()),grid_liquid_kg=float(L.sum()),grid_vapor_kg=float(V.sum()),grid_total_kg=float(W.sum()),water_residual_kg=source.M+float(W.sum())-M0,initial_vapor_kg=vap0,vapor_net_kg=float(V.sum())-vap0,vaporized_kg=vaporized,deposited_kg=deposited,liquid_only_evap_kg=evapLiquid,ice_only_sublimation_kg=sublIce,mixed_vaporization_kg=mixedVapor,heat_delivered_J=delivered,remaining_heat_bank_J=bank,source_heat_to_hydro_J=heatHydro,phase_hydro_change_J=phaseHydro,source_enthalpy_carried_J=carried,source_debit_kg=debit,source_credit_kg=credit,source_dissipated_J=srcD,face_dissipated_J=faceD,actual_Q58_face_dissipated_J=kernelD,gross_face_water_kg=gross,thermal_residual_J=thermalE(st)+heatHydro+phaseHydro-thermal0-delivered,mechanical_residual_J=mechanical(st)+srcD+faceD-mech0-heatHydro-phaseHydro,total_with_bank_residual_J=mechanical(st)+thermalE(st)+srcD+faceD+bank-total0,wet_cells=int(np.count_nonzero(L)),ice_cells=int(np.count_nonzero(I)),min_recipient_K=float(T.min()),max_recipient_K=float(T.max()),max_RH=max(rh,default=None),min_pv_Pa=min(pv,default=None),max_pv_Pa=max(pv,default=None),min_dry_p_Pa=min(pd,default=None),max_dry_p_Pa=max(pd,default=None),max_saturated_RH_error=max(sats,default=0.)))
        row('raw_initial')
        # Actual local equilibrium may deposit initial supersaturated finite vapor.
        for i in np.flatnonzero(g.valid.ravel()):equilibrate(int(i),float(L[i]))
        row('equilibrated_initial')
        for target in targets[1:]:
            while t<target:
                dt=min(route_dt_s,target-t)
                for a,b,d,w in (self._full if step%2==0 else self._full[::-1]):
                    if not len(a):continue
                    va=v[a].copy();vb=v[b].copy();acc=np.zeros(3);self._native(v,g.z,A,a,b,d,w,len(a),dt,p.nu,p.n,p.g,acc);kernelD+=float(acc[0])*p.g*RHO
                    for k in np.flatnonzero((v[a]!=va)|(v[b]!=vb)):
                        i,j=int(a[k]),int(b[k]);oi,oj=float(va[k]),float(vb[k])
                        if v[i]<oi:s,r,oldv=i,j,oi
                        elif v[j]<oj:s,r,oldv=j,i,oj
                        else:raise AssertionError('credit without debit')
                        dm=(oldv-float(v[s]))*RHO
                        if dm>L[s]+1e-12*max(1.,L[s]):raise AssertionError('immobile water transport')
                        dm=min(dm,float(L[s]));ls,lr=float(L[s]),float(L[r]);ns=ls-dm;nr=lr+dm
                        hs=q80.hydro(ls,A[s],p.g)-q80.hydro(ns,A[s],p.g);hr=q80.hydro(nr,A[r],p.g)-q80.hydro(lr,A[r],p.g);en=dm*h[s];D=p.g*(g.z[s]-g.z[r])*dm+hs-hr
                        if D < -1e-12*max(1.,abs(hs),abs(hr)):raise AssertionError('face energy increase')
                        W[s]-=dm;W[r]+=dm;E[s]-=en+hs;E[r]+=en+hr;faceD+=D;gross+=dm;transferCount+=1;equilibrate(s,ns);equilibrate(r,nr)
                nt=target if dt==target-t else t+dt
                if nt<=t or step>=1000000+len(targets):raise ValueError('stagnation')
                t=nt;step+=1
            if target in thermal:
                req=math.fsum(f.watts*max(0.,min(f.end_s,target)-max(f.start_s,lastThermal))for f in ps);lastThermal=target;got,delta=source.heat(req,bank);bank-=got;delivered+=got;heatHydro+=delta
                before=source.state();i=self.ice.cell;li=float(L[i]);r=source.release(g,v,enabled);dm=r['debit_kg']
                if dm>0:
                    hl=q80.hydro(li+dm,A[i],p.g)-q80.hydro(li,A[i],p.g);W[i]+=dm;E[i]+=r['carried_J']+hl
                    phaseHydro+=source.state()['hydro_J']-(before['hydro_J']-r['hydro_release_J']);equilibrate(i,li+dm)
                else:v[i]=li/RHO
                carried+=r['carried_J'];srcD+=r['diss_J'];debit+=dm;credit+=r['credit_kg']
                events.append(dict(time_s=t,heat_requested_J=req,heat_delivered_J=got,source_liquid_after_kg=source.state()['liquid_kg'],receiving_liquid_after_kg=float(L[i]),receiving_ice_after_kg=float(I[i]),receiving_vapor_after_kg=float(V[i]),**r))
            if target in rec or target==duration_s:row()
        return dict(liquid=L.reshape(g.shape),ice=I.reshape(g.shape),vapor=V.reshape(g.shape),temperature=T.reshape(g.shape),energy=E.reshape(g.shape),rows=rows,events=events,seconds=time.perf_counter()-clock,steps=step,full_faces=sum(len(c[0])for c in self._full),transfers=transferCount,initial_total_with_bank_J=total0,max_water_residual_kg=max(abs(r['water_residual_kg'])for r in rows),max_thermal_residual_J=max(abs(r['thermal_residual_J'])for r in rows),max_mechanical_residual_J=max(abs(r['mechanical_residual_J'])for r in rows),max_total_residual_J=max(abs(r['total_with_bank_residual_J'])for r in rows),max_face_diss_difference_J=max(abs(r['face_dissipated_J']-r['actual_Q58_face_dissipated_J'])for r in rows))
