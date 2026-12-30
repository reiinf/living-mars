"""Finite conditional saline surface routing (actual Q88) + local rigid gas
(actual Q86 U/saturation). Q63 warm water activity only; unsupported saline
cold/concentrated/dry-vapor equilibria reject, never use pure-water aw for salt."""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);x=importlib.util.module_from_spec(spec);sys.modules[name]=x;spec.loader.exec_module(x);return x
q88=load('q92_q88',HERE.parent/'Q-88/salt-routing/model.py')
q86=load('q92_q86',HERE.parent/'Q-86/model.py')
q63=load('q92_q63',HERE.parent/'Q-63/warm-residue-path/model.py')
q80=q88.q;b=q88.b;g=q88.g;rho=q88.rho;TM=q88.TM;MW=q88.MW
RD=q86.RD;RV=q86.RV;CVD=q86.CVD;CVV=q86.CVV;UVTM=q86.UVTM
TMIN=273.35;TMAX=298.15 # Q63 .2..25 Celsius; Q88 aligned TM273.16
class Unsupported(ValueError):pass

def warm_aw(T,W,S):
    """Actual Q63 aw only within jointly valid all-dissolved warm branch."""
    if not TMIN-2e-12<=T<=TMAX+2e-12 or W<=0 or S<=0 or S/(W+S)>.20+1e-14:raise Unsupported('warm saline aw outside Q63/Q88 common domain')
    t=min(25.,max(.2,T-273.15));m=S/W/MW
    if not 0<m<=q63.msat(t)+1e-12:raise Unsupported('saline activity beyond dissolved support')
    return q63.aw(t,m)

def saline_equilibrium(W,S,E,C,A,Vg,Md,Hs,Hh,Cph):
    """Rigid local vapor root inside Q88 all-dissolved warm ≤20wt% and Q63 activity.
    W includes vapor. No cold/dry/concentrated branch extrapolation."""
    # Conservative common solution limit: Wcond >= 4 S. If not enough finite
    # solvent exists even after complete condensation, no supported candidate.
    wmin=4*S
    if W<wmin:raise Unsupported('saline atmospheric equilibrium requires unsupported concentrated/dry branch')
    # Solve on solvent mass directly. Subtracting W-v near a tiny saline
    # concentration endpoint loses the trace salt's representable solvent.
    def balance(T,wc):
        return (W-wc)*RV*T/Vg-warm_aw(T,wc,S)*q86.psat(T)
    if balance(TMIN,wmin)<0:raise Unsupported('saline atmospheric equilibrium exceeds warm dilute concentration bracket')
    upper=TMAX
    if balance(upper,wmin)<0:
        upper=brentq(lambda T:balance(T,wmin),TMIN,TMAX,xtol=1e-12)
    def candidate(T):
        if balance(T,wmin)<0:
            # At the numerically represented concentration endpoint, use exact
            # bound only within residual tolerance, not a physical cap.
            if abs(balance(T,wmin))>1e-7:raise Unsupported('saline vapor root exceeds supported solvent')
            wc=wmin
        else:wc=brentq(lambda wc:balance(T,wc),wmin,W,xtol=np.nextafter(0.,1.))if W>wmin else wmin
        v=W-wc;c=q88.Cell(wc,S,C,A,Hs,Hh,Cph)
        st=c.state(T-TM,q88.salt.Phases(wc,S,0.,0.,0.,0.))
        U=st['E']+Md*CVD*(T-TM)+v*q86.uv(T)
        return U,st,v
    elo=candidate(TMIN)[0];ehi=candidate(upper)[0]
    if E<elo-1e-7:raise Unsupported('saline cold vapor equilibrium unsupported; no cold aw')
    if E>ehi+1e-7:raise Unsupported('saline hot or concentrated vapor equilibrium unsupported')
    # Monotone sensible+latent on selected local warm branch.
    if ehi<elo:raise Unsupported('nonmonotone warm saline energy')
    T=TMIN if E<=elo else upper if E>=ehi else brentq(lambda T:candidate(T)[0]-E,TMIN,upper,xtol=1e-12,rtol=4*np.finfo(float).eps)
    U,st,v=candidate(T)
    if abs(U-E)>1e-6+1e-12*max(1.,abs(E)):raise Unsupported('saline energy inverse residual')
    aw=warm_aw(T,st['liquid_water'],S);pv=v*RV*T/Vg
    if abs(pv-aw*q86.psat(T))>1e-6:raise Unsupported('saline vapor pressure residual')
    return dict(st,vapor=v,T_K=T,aw=aw,pv_Pa=pv,peq_Pa=aw*q86.psat(T),total_E=U,branch='warm_saline_equilibrium')

def phase(W,S,E,C,A,Vg,Md,oldv,access,Hs=0.,Hh=-1800.,Cph=130.):
    if not all(math.isfinite(x)for x in (W,S,E,C,A,Vg,Md,oldv)) or min(W,S,Vg,Md,oldv)<0 or min(C,A)<=0 or oldv>W or (Vg==0 and (Md!=0 or oldv!=0)) or (Vg>0 and Md<=0) or type(access)is not bool:raise ValueError('finite local saline gas')
    if S==0:
        T,v,I,L,h,P,H=q86.phase(W,E,C,A,Vg,Md,oldv,access,g)
        pv=v*RV*T/Vg if Vg else None
        return dict(t=T-TM,T_K=T,liquid_water=L,dissolved_salt=0.,ice=I,hh_salt=0.,hh_water=0.,halite=0.,mobile=L,hydro=P,E=H+P,hW=h,hS=0.,vapor=v,pv_Pa=pv,peq_Pa=q86.psat(T)if Vg else None,aw=1. if Vg and access else None,total_E=H+P,branch='pure_Q86')
    if not access or Vg==0:
        c=q88.Cell(W-oldv,S,C+Md*CVD+oldv*CVV,A,Hs,Hh,Cph)
        s=c.solve(E-oldv*UVTM);T=s['t']+TM;U=s['E']+oldv*UVTM
        return dict(s,vapor=oldv,T_K=T,aw=None,pv_Pa=oldv*RV*T/Vg if Vg else None,peq_Pa=None,total_E=U,branch='sealed_Q88')
    return saline_equilibrium(W,S,E,C,A,Vg,Md,Hs,Hh,Cph)

class Routing(q88.Routing):
    def __init__(self,grid,source,W,S,T,C,Vg,pdry,RH,access=True,Hs=0.,Hh=-1800.,Cph=130.):
        super().__init__(grid,source,W,S,T,C,Hs,Hh,Cph)
        def arr(x):return np.broadcast_to(np.asarray(x,float),grid.shape).ravel().copy()
        self.Vg=arr(Vg);pd=arr(pdry);rh=arr(RH);self.access=np.broadcast_to(np.asarray(access),grid.shape).ravel().copy()
        if not all(np.all(np.isfinite(a))for a in (self.Vg,pd,rh)) or not np.all((self.Vg>=0)&(pd>=0)&(rh>=0)&(rh<=1.2)) or np.any((self.Vg>0)&(pd<=0)) or self.access.dtype!=bool:raise ValueError('gas initial state')
        self.access&=grid.valid.ravel();self.Md=pd*self.Vg/(RD*self.T)
        # Initial relative humidity is relative to pure phase saturation Q45,
        # not relative to unknown saline activity. Initial finite gas stock
        # can condense/evaporate only by supported equilibrium.
        self.V0=np.array([r*q86.satmass(t,v)for r,t,v in zip(rh,self.T,self.Vg)])
        self.U0=self.E+self.Md*CVD*(self.T-TM)+self.V0*q86.uv(self.T);self.Wtot=self.W+self.V0
        for a in (self.Vg,self.Md,self.V0,self.U0,self.Wtot,self.access):a.flags.writeable=False
    def simulate(self,powers,bank,duration,thermal_dt,route_dt,enabled=True,record=4):
        if not all(math.isfinite(x)for x in (bank,duration,thermal_dt,route_dt)) or not 0<=bank<=1e15 or min(duration,thermal_dt,route_dt)<=0 or duration/min(thermal_dt,route_dt)>1e6 or type(record)!=int or not 1<=record<=1000 or type(enabled)!=bool:raise ValueError('finite schedule')
        powers=tuple(powers)
        if any(not isinstance(f,b.Power) or f.end_s>duration for f in powers) or any(y.start_s<x.end_s for x,y in zip(powers,powers[1:])):raise ValueError('power intervals')
        W=self.Wtot.copy();S=self.S.copy();E=self.U0.copy();A=self._g.area;z=self._g.z;C=self.C;Vg=self.Vg;Md=self.Md;V=self.V0.copy();grid=self._g
        # Raw initial phase for diagnostics; no unsupported aw evaluated here.
        states=[]
        for i in range(len(W)):
            c=q88.Cell(float(self.W[i]),float(S[i]),float(C[i]),float(A[i]),self.hs,self.hh,self.cp);t=self.T[i]-TM;st=c.state(t,c.assemblage(t));states.append(dict(st,vapor=float(V[i]),T_K=float(self.T[i]),aw=None,pv_Pa=float(V[i])*RV*float(self.T[i])/float(Vg[i]) if Vg[i]else None,peq_Pa=None,total_E=float(E[i]),branch='raw'))
        v=np.array([s['mobile']/rho for s in states]);source=b.Packet(self.source,g);s0=source.state();bank0=bank;mass0=self.source.mass_kg+float(W.sum());salt0=float(S.sum());vap0=float(V.sum())
        def thermalE(s):return s['thermal_J']+float(sum(E[i]-states[i]['hydro']for i in range(len(W))))
        def mechanical(s):return g*(self.source.bed_m*s['water_kg']+float(np.dot(z,W+S)))+s['hydro_J']+sum(x['hydro']for x in states)
        thermal0=thermalE(s0);mech0=mechanical(s0);Dsrc=Dface=Dnative=Hsrc=Hp=delivered=debit=grossW=grossS=vaporize=deposit=0.;t=last=0.;step=0;rows=[];events=[]
        def eq(i,expected_mobile):
            nonlocal Hp,vaporize,deposit
            s=phase(float(W[i]),float(S[i]),float(E[i]),float(C[i]),float(A[i]),float(Vg[i]),float(Md[i]),float(V[i]),bool(self.access[i]),self.hs,self.hh,self.cp)
            if abs(s['total_E']-E[i])>2e-6+2e-12*max(1.,abs(E[i])):raise ValueError('local total energy residual')
            dv=s['vapor']-V[i];vaporize+=max(0.,dv);deposit+=max(0.,-dv);V[i]=s['vapor'];states[i]=s;Hp+=s['hydro']-q88.hydro(expected_mobile,A[i]);v[i]=s['mobile']/rho
        def row(stage='evolved'):
            a=source.state();ph={k:float(sum(s[k]for s in states))for k in ('liquid_water','dissolved_salt','ice','hh_water','hh_salt','halite','vapor')}
            for i,s in enumerate(states):
                if min(s[k]for k in ph)<0 or abs(s['liquid_water']+s['ice']+s['hh_water']+s['vapor']-W[i])>1e-9 or abs(s['dissolved_salt']+s['hh_salt']+s['halite']-S[i])>1e-9:raise ValueError('finite saline inventory')
            thermal=thermalE(a);M=mechanical(a)
            aw=[s['aw']for s in states if s['aw']is not None];sat=[abs(s['pv_Pa']-s['peq_Pa'])for s in states if s['branch']=='warm_saline_equilibrium']
            rows.append(dict(t=t,stage=stage,source=a,phases=ph,W_error=a['water_kg']+float(W.sum())-mass0,S_error=float(S.sum())-salt0,bank=bank,delivered=delivered,source_debit=debit,gross_W=grossW,gross_S=grossS,Dsrc=Dsrc,Dface=Dface,Dnative=Dnative,Hsrc=Hsrc,Hp=Hp,vapor_net=float(V.sum())-vap0,vapor_initial=vap0,vaporize=vaporize,deposit=deposit,aw_bounds=[min(aw),max(aw)]if aw else None,max_saline_saturation_residual_Pa=max(sat,default=0.),T_bounds_K=[min(s['T_K']for s in states),max(s['T_K']for s in states)],thermal_error=thermal+Hsrc+Hp-thermal0-delivered,mechanical_error=M+Dsrc+Dface-mech0-Hsrc-Hp,total_error=M+thermal+Dsrc+Dface+bank-mech0-thermal0-bank0))
        row('raw_initial')
        # Cold saline accessible fails here before routing; sealed branch retains
        # actual inherited Q88 ice/hydrohalite without unsupported aw.
        for i in np.flatnonzero(grid.valid.ravel()):eq(int(i),states[i]['mobile'])
        row('equilibrated_initial')
        thermal=set([min(duration,j*thermal_dt)for j in range(1,math.ceil(duration/thermal_dt)+1)]+[p for f in powers for p in (f.start_s,f.end_s)if p>0]);rec=set(np.linspace(0,duration,record+1).tolist());targets=sorted({0.,duration,*thermal,*rec})
        for target in targets[1:]:
            while t<target:
                dt=min(route_dt,target-t)
                for a,c,d,w in (self._full if step%2==0 else self._full[::-1]):
                    if not len(a):continue
                    va=v[a].copy();vc=v[c].copy();acc=np.zeros(3);self._native(v,z,A,a,c,d,w,len(a),dt,self.p.nu,self.p.n,g,acc);Dnative+=float(acc[0])*g*rho
                    for k in np.flatnonzero((v[a]!=va)|(v[c]!=vc)):
                        i,j=int(a[k]),int(c[k]);oi,oj=float(va[k]),float(vc[k]);s,r,oldv=(i,j,oi)if v[i]<oi else(j,i,oj)
                        dm=(oldv-v[s])*rho;st=states[s];sr=states[r];L=st['mobile'];R=sr['mobile']
                        if not 0<dm<=L+1e-12*max(1.,L):raise ValueError('mobile stock')
                        dm=min(dm,L);dw=dm*(st['liquid_water']/L);ds=dm-dw
                        # Salt and water only mobile dissolved solution, vapor and
                        # immobile ice/hydrate/salt stay local.
                        dw=min(dw,st['liquid_water']);ds=min(ds,st['dissolved_salt']);dm=dw+ds
                        if dm<=0:raise ValueError('representable debit')
                        hs=q88.hydro(L,A[s])-q88.hydro(L-dm,A[s]);hr=q88.hydro(R+dm,A[r])-q88.hydro(R,A[r]);en=dw*st['hW']+ds*st['hS'];D=g*(z[s]-z[r])*dm+hs-hr
                        if D < -1e-10:raise ValueError('negative dissipation')
                        W[s]-=dw;W[r]+=dw;S[s]-=ds;S[r]+=ds;E[s]-=en+hs;E[r]+=en+hr;Dface+=D;grossW+=dw;grossS+=ds;eq(s,L-dm);eq(r,R+dm)
                nt=target if dt==target-t else t+dt
                if nt<=t:raise ValueError('stagnation')
                t=nt;step+=1
            if target in thermal:
                req=math.fsum(f.watts*max(0.,min(f.end_s,target)-max(f.start_s,last))for f in powers);last=target;got,delta=source.heat(req,bank);bank-=got;delivered+=got;Hsrc+=delta
                before=source.state();i=self.source.cell;L=states[i]['mobile'];r=source.release(grid,v,enabled);dm=r['debit_kg']
                if dm>0:
                    W[i]+=dm;E[i]+=r['carried_J']+q88.hydro(L+dm,A[i])-q88.hydro(L,A[i]);Hp+=source.state()['hydro_J']-(before['hydro_J']-r['hydro_release_J']);eq(i,L+dm)
                else:v[i]=L/rho
                Dsrc+=r['diss_J'];debit+=dm;events.append(dict(t=t,heat=got,**r))
            if target in rec or target==duration:row()
        f={k:np.array([s[k]for s in states]).reshape(grid.shape)for k in ('t','liquid_water','dissolved_salt','ice','hh_water','hh_salt','halite','vapor')}
        f.update(E=E.reshape(grid.shape),W=W.reshape(grid.shape),S=S.reshape(grid.shape))
        return dict(fields=f,rows=rows,events=events,steps=step,initial=dict(W=mass0,S=salt0,E=thermal0+mech0+bank0),max_error={k:max(abs(r[k])for r in rows)for k in ('W_error','S_error','thermal_error','mechanical_error','total_error')},max_native_diss_error=max(abs(r['Dface']-r['Dnative'])for r in rows))
