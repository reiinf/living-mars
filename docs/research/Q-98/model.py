"""Finite conditional cold ice+NaCl-brine+vapor equilibrium on actual Q92 route.
No cold single-liquid/hydrate/halite activity extrapolation, no pressure-driven gas."""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
def load(name,p):
    spec=importlib.util.spec_from_file_location(name,p);x=importlib.util.module_from_spec(spec);sys.modules[name]=x;spec.loader.exec_module(x);return x
q92=load('q98_q92',HERE.parent/'Q-92/model.py');q88=q92.q88;q86=q92.q86
b=q92.b;TM=q92.TM;TE=q88.TE;RV=q92.RV;RD=q92.RD;CVD=q92.CVD;MW=q92.MW;g=q92.g;rho=q92.rho
# Preserve original actual Q92 dispatcher for pure, sealed, warm branches.
base_phase=q92.phase;Unsupported=q92.Unsupported
TLOW=TM+TE+1e-7 # strictly above eutectic, no latent hydrate coexistence
TUP=TM-1e-9 # strictly below pure melt datum; no zero-freezing-depression branch
def supercooled(T):
    """Actual Q45 Murphy–Koop Eq10 raw logp on supercooled range.
    Q45 public liquid phase enthalpy/psat guards warm; only vapor reference
    expression evaluated here, no unsupported supercooled caloric extrapolation.
    Use original Q45 continuity offset consistent with Q86 pure phase."""
    if not TLOW<=T<=TUP:raise Unsupported('supercooled reference limited to cold ice-brine coexistence')
    return math.exp(float(q86.q51.th._liquid_logp(T))+q86.q51.th.LIQUID_LOG_OFFSET)
def coexist_aw(T,p):
    if not TLOW<=T<=TUP or min(p.liquid_water,p.dissolved_salt,p.ice)<=0 or p.hh_salt!=0 or p.hh_water!=0 or p.halite!=0:
        raise Unsupported('cold aw requires actual positive ice+brine only')
    # chemical potential equality of brine water and ice, ideal dilute vapor,
    # negligible condensed pressure corrections; p_eq is ONE ice saturation.
    x=p.dissolved_salt/(p.liquid_water+p.dissolved_salt)
    actual=q88.salt.ice_x(T-TM)
    if abs(x-actual)>1e-10*max(1.,actual):raise Unsupported('cold aw requires actual Q46 ice liquidus')
    aw=q86.psat(T)/supercooled(T)
    if not 0<aw<1:raise Unsupported('cold coexistence activity outside finite domain')
    return aw

def cold_equilibrium(W,S,E,C,A,Vg,Md,Hs,Hh,Cph):
    """Finite cold coexistence candidate T: v_sat ice, remaining condensed
    material actual Q46 partition in Q88 caloric gauge + Q86 gas internal U.
    Bracket limited before ice vanishes, never saturated-liquid continuation."""
    if not all(math.isfinite(x)for x in(W,S,E,C,A,Vg,Md)) or min(W,S,C,A,Vg,Md)<=0:raise Unsupported('finite cold coexistence requires water, salt and rigid gas')
    # Invert on dimensionless mobile solvent fraction, not T: trace salt
    # makes the ice-liquidus E(T) enormous near pure melt. Actual Q46
    # piecewise ice liquidus inverted exactly as Q88 trace-salt solver.
    def liquid_at(T):
        xi=q88.salt.ice_x(T-TM);return S*(1-xi)/xi
    lowL=liquid_at(TLOW);highL=min(W,liquid_at(TUP))
    if not 0<lowL<highL:raise Unsupported('no positive ice+brine above eutectic; hydrate/concentrated/dry unsupported')
    def temp(L):
        x=100*S/(L+S)
        for (a,y),(z,w) in zip(q88.salt.TRAIN,q88.salt.TRAIN[1:]):
            if y-1e-12<=x<=w+1e-12:
                T=TM-(a+(z-a)*(x-y)/(w-y))
                if TLOW-1e-11<=T<=TUP+1e-11:return min(TUP,max(TLOW,T))
                break
        raise Unsupported('inverse cold liquidus outside coexistence bracket')
    def ice_mass(L):
        return W-q86.satmass(temp(L),Vg)-L
    if ice_mass(lowL)<=0:raise Unsupported('no positive ice+brine above eutectic; hydrate/concentrated/dry unsupported')
    if ice_mass(highL)<=0:
        root=W*brentq(lambda f:ice_mass(f*W),lowL/W,highL/W,xtol=np.nextafter(0.,1.),maxiter=500)
        highL=max(lowL,root-1e-12*max(1.,root))
    if not highL>lowL or ice_mass(highL)<=0:raise Unsupported('no finite positive ice+brine coexistence mass bracket')
    def candidate(L):
        T=temp(L);v=q86.satmass(T,Vg);wc=W-v;I=wc-L
        if wc<=0 or I<=0:raise Unsupported('finite vapor leaves no coexistence')
        c=q88.Cell(wc,S,C,A,Hs,Hh,Cph);p=q88.salt.Phases(L,S,I,0.,0.,0.)
        aw=coexist_aw(T,p);s=c.state(T-TM,p)
        U=s['E']+Md*CVD*(T-TM)+v*q86.uv(T)
        return U,s,v,aw,T
    elo=candidate(lowL)[0];ehi=candidate(highL)[0]
    if not ehi>elo:raise Unsupported('nonmonotone cold coexistence caloric bracket')
    if E<elo:raise Unsupported('below supported ice+brine energy; eutectic/hydrate unsupported')
    if E>ehi:raise Unsupported('above supported ice+brine energy; single cold brine unsupported')
    L=lowL if E<=elo else highL if E>=ehi else W*brentq(lambda f:candidate(f*W)[0]-E,lowL/W,highL/W,xtol=np.nextafter(0.,1.),maxiter=500)
    U,s,v,aw,T=candidate(L);pv=v*RV*T/Vg;peq=aw*supercooled(T)
    if abs(U-E)>1e-6+1e-12*max(1.,abs(E)) or abs(pv-peq)>1e-7:raise Unsupported('cold coexistence inverse residual')
    return dict(s,vapor=v,T_K=T,aw=aw,pv_Pa=pv,peq_Pa=peq,total_E=U,branch='cold_ice_brine_equilibrium')

def phase(W,S,E,C,A,Vg,Md,oldv,access,Hs=0.,Hh=-1800.,Cph=130.):
    if S==0 or not access or Vg==0:return base_phase(W,S,E,C,A,Vg,Md,oldv,access,Hs,Hh,Cph)
    if not all(math.isfinite(x)for x in(W,S,E,C,A,Vg,Md,oldv)) or min(W,S,Vg,Md,oldv)<0 or min(C,A)<=0 or oldv>W or Md<=0 or type(access)is not bool:raise ValueError('finite local gas state')
    # Warm validated actual Q92 first; if it rejects, test the strictly disjoint
    # supported cold ice+brine phase. Never fall back to pure aw for salt.
    try:return base_phase(W,S,E,C,A,Vg,Md,oldv,access,Hs,Hh,Cph)
    except Unsupported as warm:
        try:return cold_equilibrium(W,S,E,C,A,Vg,Md,Hs,Hh,Cph)
        except Unsupported as cold:raise Unsupported('unsupported saline vapor state: warm ['+str(warm)+']; cold ['+str(cold)+']')from None

class Routing(q92.Routing):
    """Research-only isolated actual Q92 wrapper: use identical route code and
    swap only the local phase dispatcher within this fresh module instance.
    Single-thread run, restore prior dispatcher in finally."""
    def simulate(self,*args,**kwargs):
        prior=q92.phase
        calls={};max_cold=0.
        def dispatch(*a,**kw):
            nonlocal max_cold
            s=phase(*a,**kw);k=s['branch'];calls[k]=calls.get(k,0)+1
            if k=='cold_ice_brine_equilibrium':max_cold=max(max_cold,abs(s['pv_Pa']-s['peq_Pa']))
            return s
        try:
            q92.phase=dispatch
            r=super().simulate(*args,**kwargs);r['phase_calls']=calls;r['max_cold_saturation_residual_Pa']=max_cold;return r
        finally:q92.phase=prior
