"""Finite cold all-dissolved NaCl vapor closure on exact Q98 and Q50 sources.
Research only, conditional 1-bar activity model with rigid dilute ideal vapor;
Q88 cold linear sensible gauge is not a full chemical thermodynamic EOS.
"""
from pathlib import Path
import math,sys,importlib.util
import numpy as np
from scipy.optimize import brentq
P=Path(__file__).resolve().parents[1]
def load(name,p):
    z=importlib.util.spec_from_file_location(name,P/p);v=importlib.util.module_from_spec(z);sys.modules[name]=v;z.loader.exec_module(v);return v
q98=load('q104_q98','Q-98/model.py');q50=load('q104_q50','Q-50/vapor-pore/model.py')
q92=q98.q92;q88=q98.q88;q86=q98.q86;b=q92.b;TM=q98.TM;MW=q98.MW;RV=q98.RV;RD=q98.RD;CVD=q98.CVD;CVV=q86.CVV;UVTM=q86.UVTM;g=q98.g;rho=q98.rho
Unsupported=q98.Unsupported
base_phase=q98.phase
TMIN=263.15;TMAX=273.15;MMAX=3.
# For a single brine to be accepted require both independent empirical
# liquidus and aqueous water-chemical-potential ice criteria. No smoothing.
# At the measured/Q46 boundary Q50 and Q45 may disagree, so ambiguous cases
# are rejected rather than cap a_w or impose ice-free saturation.
def aw(T,water,salt):
    if not TMIN<=T<=TMAX or min(water,salt)<=0:raise Unsupported('single cold activity requires finite positive NaCl solution within 263.15..273.15 K')
    m=salt/water/MW
    if not 0<m<=MMAX:raise Unsupported('single cold activity outside Q50 molality')
    return q50.activity(T-273.15,m)

def criteria(T,w,s):
    a=aw(T,w,s);pi=q86.psat(T);pl=q98.supercooled(T);peq=a*pl;x=s/(w+s)
    xi=q88.salt.ice_x(T-TM);xh=q88.salt.hh_x(T-TM)
    # mu_w(aq)-mu_w(ice) divided by RT, dimensionless for ideal vapor
    affinity=math.log(peq/pi)
    return dict(molality=s/w/MW,aw=a,p_eq_Pa=peq,p_ice_Pa=pi,p_pure_liquid_Pa=pl,x=x,x_ice=xi,x_hh=xh,log_mu_w_minus_ice_over_RT=affinity,
                phase_ok=xi<x<xh and affinity<0.)

def cold_single(W,S,E,C,A,Vg,Md,Hs,Hh,Cph):
    if not all(math.isfinite(x)for x in(W,S,E,C,A,Vg,Md,Hs,Hh,Cph)) or min(W,S,C,A,Vg,Md)<=0:raise Unsupported('single cold brine requires positive finite stocks')
    # For well-conditioned all-liquid energy inverse use finite gas+water
    # saturation at fixed T, candidate chemistry within Akinfiev Q50 domain.
    # Bound hydro variation so E increases with v rather than permit an
    # unphysical huge shallow-water proxy at vanishing area.
    if g*(W+S)/(rho*A)>=1.e6:raise Unsupported('single cold hydro proxy outside monotone energy support')
    wmin=S/(MMAX*MW)
    while S/wmin/MW>MMAX:wmin=np.nextafter(wmin,math.inf)
    if not wmin<W:raise Unsupported('single cold candidate beyond Q50 solvent inventory')
    def balance(T,w):return (W-w)*RV*T/Vg-aw(T,w,S)*q98.supercooled(T)
    if balance(TMIN,wmin)<0:raise Unsupported('finite vapor leaves no Q50 salinity bracket')
    hi=TMAX
    if balance(hi,wmin)<0:hi=brentq(lambda T:balance(T,wmin),TMIN,TMAX,xtol=5e-14)
    def candidate(T):
        low=balance(T,wmin)
        if low<0:
            if abs(low)>1e-8:raise Unsupported('outside concentration endpoint')
            wc=wmin
        else:wc=brentq(lambda w:balance(T,w),wmin,W,xtol=np.nextafter(0.,1.),maxiter=500)
        v=W-wc;c=q88.Cell(wc,S,C,A,Hs,Hh,Cph);c.check()
        st=c.state(T-TM,q88.salt.Phases(wc,S,0.,0.,0.,0.))
        U=st['E']+Md*CVD*(T-TM)+v*q86.uv(T)
        return U,st,v
    # Non-equilibrium candidate branch only used for bracket; returned state
    # must pass independent strict stability tests below. Check E monotonic
    # at activity parameter knots and interior points (conditional model).
    nodes=sorted(set([*np.linspace(TMIN,hi,9),*[t for t in (268.15,)if TMIN<t<hi]]))
    ens=[candidate(float(t))[0]for t in nodes]
    if any(b<=a for a,b in zip(ens,ens[1:])):raise Unsupported('single cold energy bracket nonmonotone')
    if E<ens[0] or E>ens[-1]:raise Unsupported('single cold energy outside strict Q50 temperature/salinity bracket')
    T=float(TMIN if E==ens[0] else hi if E==ens[-1] else brentq(lambda T:candidate(T)[0]-E,TMIN,hi,xtol=5e-14,maxiter=500))
    U,st,v=candidate(T);w=st['liquid_water'];crit=criteria(T,w,S)
    if not crit['phase_ok']:raise Unsupported('single cold actual Q46 phase / chemical potential ice inequality disagree or boundary')
    actual=q88.Cell(w,S,C,A,Hs,Hh,Cph).assemblage(T-TM)
    if actual.ice or actual.hh_salt or actual.hh_water or actual.halite or actual.liquid_water!=w or actual.dissolved_salt!=S:raise Unsupported('actual Q88 phase is not all-dissolved cold liquid')
    pv=v*RV*T/Vg;peq=crit['p_eq_Pa']
    if abs(U-E)>1e-6+1e-12*max(1.,abs(E)) or abs(pv-peq)>1e-6:raise Unsupported('single cold inverse residual')
    return dict(st,vapor=v,T_K=T,aw=crit['aw'],pv_Pa=pv,peq_Pa=peq,total_E=U,branch='cold_single_brine_Q50',chemical=crit)

def phase(W,S,E,C,A,Vg,Md,oldv,access,Hs=0.,Hh=-1800.,Cph=130.):
    # Pure, sealed and no-geometry cases never enter a new accessible branch;
    # original validation (including oldv and exact bool access) preserved.
    if S==0 or not access or Vg==0:return base_phase(W,S,E,C,A,Vg,Md,oldv,access,Hs,Hh,Cph)
    try:return base_phase(W,S,E,C,A,Vg,Md,oldv,access,Hs,Hh,Cph)
    except Unsupported as prior:
        try:return cold_single(W,S,E,C,A,Vg,Md,Hs,Hh,Cph)
        except Unsupported as now:raise Unsupported('Q98 ['+str(prior)+']; Q104 ['+str(now)+']')from None

class Routing(q98.Routing):
    """Use actual Q92 route and local finite Q104 phase. Restore dispatcher."""
    def simulate(self,*args,**kwargs):
        prior=q92.phase;calls={};residual=0.;aff=[]
        def dispatch(*args,**kwargs):
            nonlocal residual
            s=phase(*args,**kwargs);k=s['branch'];calls[k]=calls.get(k,0)+1
            if k=='cold_single_brine_Q50':
                residual=max(residual,abs(s['pv_Pa']-s['peq_Pa']));aff.append(s['chemical']['log_mu_w_minus_ice_over_RT'])
            return s
        try:
            q92.phase=dispatch
            r=q92.Routing.simulate(self,*args,**kwargs);r['phase_calls']=calls;r['single_sat_residual_Pa']=residual;r['single_affinity_bounds']=list((min(aff),max(aff)))if aff else None
            return r
        finally:q92.phase=prior
