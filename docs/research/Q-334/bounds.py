"""Q334 research-only: SI upper screens for a specified cold, passive 1D path."""
from dataclasses import dataclass
from math import exp, isfinite, pi, fsum, log, log10, log1p
def scalar(x,n):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or not isfinite(x):
        raise ValueError(f'{n}: finite real required')
    return x
def pos(x,n):
    if scalar(x,n)<=0:raise ValueError(f'{n}: positive required')
    return x
@dataclass(frozen=True)
class Geometry:
    f:float
    H_m:float
    L_m:float
    cold_K:float=250.
    hot_K:float=300.
    def __post_init__(self):
        if not 0<pos(self.f,'area fraction')<=1:raise ValueError('area fraction exceeds one')
        for x,n in [(self.H_m,'H m'),(self.L_m,'L m'),(self.cold_K,'cold K'),(self.hot_K,'hot K')]:pos(x,n)
        if self.hot_K<=self.cold_K:raise ValueError('no positive energy excess')
    @property
    def dT(self):return self.hot_K-self.cold_K
@dataclass(frozen=True)
class Material:
    rho_kg_m3:float
    cp_J_kg_K:float
    k_W_m_K:float
    def __post_init__(self):
        for x,n in [(self.rho_kg_m3,'rho kg/m3'),(self.cp_J_kg_K,'cp J/kg/K'),(self.k_W_m_K,'k W/m/K')]:pos(x,n)
    @property
    def C(self):return self.rho_kg_m3*self.cp_J_kg_K
    @property
    def alpha(self):return self.k_W_m_K/self.C
def _from_log(x):
    # Underflow means unavailable in the floating representation, NOT zero heat.
    black=log(float.fromhex('0x1.0000000000000p-1022'))
    return exp(x) if x>=black else None
def path_factor(Fo):
    """Dimensionless cumulative right-boundary heat for unit slab.
    For small Fo, deliberately use a rigorous positive image-series ceiling.
    Return natural log of factor to retain tiny values.
    """
    pos(Fo,'Fo')
    if Fo<.025:
        p=log(4)+.5*(log(Fo)-log(pi))-.25/Fo-log1p(-exp(-2/Fo))
        # Independently the integral of steady flux is an upper bound.
        return min(p,log(Fo)),'positive heat-kernel upper bound'
    e=fsum((-1)**n*exp(-n*n*pi*pi*Fo)/(n*n) for n in range(1,151))
    val=Fo-1/6-2/(pi*pi)*e
    if not val>0 or val>Fo:raise ArithmeticError('fixed-face series not in physical interval')
    return log(val),'fixed-face analytical cumulative'
def screen(g,m,t_s):
    pos(t_s,'elapsed s')
    storage=g.f*g.H_m*m.C*g.dT
    qsteady=g.f*m.k_W_m_K*g.dT/g.L_m
    Fo=m.alpha*t_s/(g.L_m*g.L_m)
    lfact,method=path_factor(Fo)
    logpath=log(g.f*m.C*g.L_m*g.dT)+lfact
    # Path maximum and stock both apply to received excess heat; their min is a
    # necessary cumulative bound, not a simultaneous coupled-source solution.
    stock_limited=log(storage)<=logpath
    logjoint=min(logpath,log(storage))
    joint=storage if stock_limited else _from_log(logjoint)
    return dict(t_s=t_s,Fo=Fo,available_J_m2=storage,steady_average_ceiling_W_m2=qsteady,
      log10_path_J_m2=logpath/log(10),path_ceiling_J_m2=_from_log(logpath),
      log10_combined_J_m2=logjoint/log(10),combined_ceiling_J_m2=joint,
      path_method=method,
      stock_limiting_this_upper_screen=stock_limited)
def rectangle_upper(g,low,high,t_s):
    """Loose joint cap over a rectangular screen of constant material choices.
    Max stored heat at Cmax; max cold-path delivery at kmax,Cmin.
    The two maxima are NOT from one simultaneously realizable material.
    """
    if any(a>b for a,b in [(low.rho_kg_m3,high.rho_kg_m3),(low.cp_J_kg_K,high.cp_J_kg_K),(low.k_W_m_K,high.k_W_m_K)]):
        raise ValueError('unordered screen')
    optimistic_path=Material(low.rho_kg_m3,low.cp_J_kg_K,high.k_W_m_K)
    a=screen(g,optimistic_path,t_s)
    s=g.f*g.H_m*high.C*g.dT
    logjoint=min(log10(s),a['log10_path_J_m2'])
    joint=s if log10(s)<=a['log10_path_J_m2'] else a['path_ceiling_J_m2']
    return dict(t_s=t_s,Fo_at_fast_path_corner=a['Fo'],max_possible_stock_J_m2=s,
      max_steady_average_W_m2=a['steady_average_ceiling_W_m2'],
      log10_path_upper_J_m2=a['log10_path_J_m2'],path_upper_J_m2=a['path_ceiling_J_m2'],
      log10_joint_upper_J_m2=logjoint,joint_upper_J_m2=joint,
      path_method=a['path_method'],independent_maxima_not_one_material=True)
