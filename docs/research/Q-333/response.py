"""Research Q333: conservative constant-capacity contact and 1-D conductive slab."""
from dataclasses import dataclass
from math import ceil, expm1, exp, fsum, isfinite, log, pi

def real(x,name):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or not isfinite(x):
        raise ValueError(f'{name} must be finite real')
    return x
def pos(x,name):
    if real(x,name)<=0:raise ValueError(f'{name} must be positive')
    return x
def nonneg(x,name):
    if real(x,name)<0:raise ValueError(f'{name} must be nonnegative')
    return x

def _pair(Th,Tc,Ch,Cc,G,dt,method):
    for v,n in [(Th,'T1 K'),(Tc,'T2 K'),(Ch,'C1 J/K'),(Cc,'C2 J/K')]:pos(v,n)
    nonneg(G,'G W/K'); nonneg(dt,'dt s')
    # Stable reduced heat capacity; no assumption that addressable masses are equal.
    small,large=sorted((Ch,Cc))
    eq=small/(1+small/large)
    pos(eq,'representable reduced C J/K')
    x=G*dt/eq
    f=(-expm1(-x) if method=='exact' else (x/(1+x) if isfinite(x) else 1.))
    q=real((eq*f)*(Th-Tc),'representable transferred J')
    return pos(Th-q/Ch,'result T1 K'),pos(Tc+q/Cc,'result T2 K'),q

def pair_exact(T_hot,T_cold,C_hot_j_k,C_cold_j_k,G_w_k,dt_s):
    return _pair(T_hot,T_cold,C_hot_j_k,C_cold_j_k,G_w_k,dt_s,'exact')

def pair_be(T_hot,T_cold,C_hot_j_k,C_cold_j_k,G_w_k,dt_s):
    return _pair(T_hot,T_cold,C_hot_j_k,C_cold_j_k,G_w_k,dt_s,'be')

@dataclass(frozen=True)
class Slab:
    thickness_m:float=.1
    area_m2:float=1.
    conductivity_w_m_k:float=1.
    volume_capacity_j_m3_k:float=1.e6
    cold_k:float=250.
    hot_k:float=290.
    def __post_init__(self):
        for v,n in [(self.thickness_m,'L'),(self.area_m2,'A'),(self.conductivity_w_m_k,'k'),(self.volume_capacity_j_m3_k,'rho c'),(self.cold_k,'T0'),(self.hot_k,'T1')]:pos(v,n)
        if self.hot_k<=self.cold_k:raise ValueError('slab hot must exceed cold')
    @property
    def alpha_m2_s(self):return self.conductivity_w_m_k/self.volume_capacity_j_m3_k
    @property
    def diffusion_s(self):return self.thickness_m**2/self.alpha_m2_s
    @property
    def capacity_j_k(self):return self.area_m2*self.thickness_m*self.volume_capacity_j_m3_k
    @property
    def delta_k(self):return self.hot_k-self.cold_k
    @property
    def reference_energy_j(self):return self.capacity_j_k*self.delta_k
    @property
    def steady_g_w_k(self):return self.conductivity_w_m_k*self.area_m2/self.thickness_m

def _settings(p,n,fo):
    if not isinstance(p,Slab):raise ValueError('expected Slab')
    if not isinstance(n,int) or isinstance(n,bool) or not 1<=n<=1000:raise ValueError('unsupported slab discretization')
    if not fo:raise ValueError('required checkpoints')
    if any(nonneg(t,'Fo')!=t for t in fo) or any(b<=a for a,b in zip(fo,fo[1:])):raise ValueError('Fo checkpoints must increase')
    if fo[-1]>100:raise ValueError('benchmark time beyond supported domain')
def schedule(p,start,end,refine):
    # Exactly hit each requested checkpoint. The two envelopes are those fixed
    # in protocol; bounds grow at late times, not a precision-fitting loop.
    if end==start:return
    alpha=.25 if refine else 1.
    t=start
    while t<end:
        max_fo=.001 if t<.1 else .005 if t<=1. else .01*t
        jump=min(end-t,alpha*max_fo)
        yield jump*p.diffusion_s
        tnew=t+jump
        if tnew<=t:raise ArithmeticError('time interval below resolution')
        t=tnew

def _matrix_factor(C,G,dt,ext_left=0.,ext_right=0.):
    # A stable M-matrix, multiply original E-rate equation by 1/C per row.
    n=len(C);d=[0.]*n;lo=[0.]*n;up=[0.]*n
    for i,c in enumerate(C):
        gl=G[i-1] if i>0 else ext_left
        gr=G[i] if i<n-1 else ext_right
        lo[i]=-dt*gl/c if i else 0.
        up[i]=-dt*gr/c if i<n-1 else 0.
        d[i]=1+dt*(gl+gr)/c
    factor=[0.]*n
    for i in range(1,n):
        factor[i]=lo[i]/d[i-1]
        d[i]-=factor[i]*up[i-1]
    return factor,d,up

def _solve(factors,rhs):
    f,d,up=factors;n=len(d)
    x=rhs.copy()
    for i in range(1,n):x[i]-=f[i]*x[i-1]
    x[-1]/=d[-1]
    for i in range(n-2,-1,-1):x[i]=(x[i]-up[i]*x[i+1])/d[i]
    return x

def dirichlet_slab(props,n,fo_checkpoints,*,refine=False):
    """Finite volumes, fixed face temperatures. Extensive E and flux in SI."""
    p=props;_settings(p,n,fo_checkpoints)
    G0=p.steady_g_w_k*n
    # State theta_K relative to cold, so cancellation does not obscure tiny early signals.
    C=[p.capacity_j_k/n]*n;G=[G0]*(n-1);front=2*G0
    z=[0.]*n
    qin=qout=prev=0.;rows=[];steps=0;max_res=0.;max_overshoot=0.
    for fo in fo_checkpoints:
        for dt in schedule(p,prev,fo,refine):
            rhs=z.copy();rhs[0]+=dt*front*p.delta_k/C[0]
            z=_solve(_matrix_factor(C,G,dt,front,front),rhs)
            qin+=dt*front*(p.delta_k-z[0]);qout+=dt*front*z[-1]
            U=fsum(x*c for x,c in zip(z,C))
            max_res=max(max_res,abs(U-(qin-qout)))
            max_overshoot=max(max_overshoot,0.,max(z)-p.delta_k,-min(z));steps+=1
        prev=fo
        rows.append(dict(Fo=fo,t_s=fo*p.diffusion_s,right_J=qout,left_J=qin,stored_J=fsum(x*c for x,c in zip(z,C)),
                         last_face_flux_W=front*z[-1],hot_halfcell_K=p.cold_k+z[0],cold_halfcell_K=p.cold_k+z[-1]))
    return dict(n=n,refine=refine,steps=steps,max_balance_residual_J=max_res,max_temperature_overshoot_K=max_overshoot,rows=rows)

def finite_slab(props,n,fo_checkpoints,h_w_m2_k,*,refine=False):
    """Node at either end has finite capacity = capacity of whole material path."""
    p=props;_settings(p,n,fo_checkpoints);pos(h_w_m2_k,'h W/m2/K')
    G=p.steady_g_w_k*n
    Gface=1/(1/(h_w_m2_k*p.area_m2)+1/(2*G))
    edge=[Gface]+[G]*(n-1)+[Gface]
    C=[p.capacity_j_k]+[p.capacity_j_k/n]*n+[p.capacity_j_k]
    z=[p.delta_k]+[0.]*(n+1)
    E0=p.reference_energy_j
    def energy(x):return fsum(t*c for t,c in zip(x,C))
    def entropy(x):return fsum(c*log(1+t/p.cold_k) for t,c in zip(x,C))
    prev=0.;rows=[];steps=0;max_res=0.;max_overshoot=0.;max_entropy_decrease=0.;max_leaving_energy_residual=0.
    accumulated_left=accumulated_right=0.;entropy_prev=entropy(z)
    max_center_range=0.
    for fo in fo_checkpoints:
        for dt in schedule(p,prev,fo,refine):
            nz=_solve(_matrix_factor(C,edge,dt),z)
            qleft=dt*Gface*(nz[0]-nz[1]);qright=dt*Gface*(nz[-2]-nz[-1])
            accumulated_left+=qleft;accumulated_right+=qright
            max_leaving_energy_residual=max(max_leaving_energy_residual,
                abs(C[0]*(nz[0]-z[0])+qleft),abs(C[-1]*(nz[-1]-z[-1])-qright))
            max_res=max(max_res,abs(energy(nz)-E0))
            max_overshoot=max(max_overshoot,0.,max(nz)-max(z),min(z)-min(nz))
            en=entropy(nz);max_entropy_decrease=max(max_entropy_decrease,entropy_prev-en)
            entropy_prev=en;z=nz;steps+=1
            max_center_range=max(max_center_range,max(z[1:-1])-min(z[1:-1]))
        prev=fo
        # Boundary surface temperatures reconstructed from the interface-resistance law;
        # report both, not the half-cell range as if it were the full gradient.
        q_l=Gface*(z[0]-z[1]);q_r=Gface*(z[-2]-z[-1])
        left_surface=z[0]-q_l/(h_w_m2_k*p.area_m2)
        right_surface=z[-1]+q_r/(h_w_m2_k*p.area_m2)
        rows.append(dict(Fo=fo,t_s=fo*p.diffusion_s,hot_K=p.cold_k+z[0],receiver_K=p.cold_k+z[-1],
                         path_mean_K=p.cold_k+fsum(z[1:-1])/n,path_left_face_K=p.cold_k+left_surface,path_right_face_K=p.cold_k+right_surface,
                         path_center_range_K=max(z[1:-1])-min(z[1:-1]),path_face_range_K=left_surface-right_surface,
                         E_source_left_J=C[0]*z[0],E_receiver_J=C[-1]*z[-1],E_path_J=fsum(z[1:-1])*C[1],
                         cumulative_left_J=accumulated_left,cumulative_right_J=accumulated_right,entropy_J_K=entropy_prev))
    return dict(n=n,h_W_m2_K=h_w_m2_k,refine=refine,steps=steps,max_balance_residual_J=max_res,max_step_temperature_overshoot_K=max_overshoot,
                max_step_entropy_decrease_J_K=max_entropy_decrease,max_step_endpoint_flux_residual_J=max_leaving_energy_residual,
                max_path_center_range_K=max_center_range,rows=rows)

def series_dirichlet(fo):
    """Independent dimensionless eigenfunction sums for the fixed-face PDE."""
    pos(fo,'Fo')
    # Terms for smallest protocol Fo=.01 decay well before this count.
    if fo<1.e-4:raise ValueError('series cancellation/term count outside test domain')
    es=[exp(-((n*pi)**2)*fo) for n in range(1,151)]
    r=fo-1/6-2/pi**2*fsum((-1)**n*e/n**2 for n,e in enumerate(es,1))
    l=fo+1/3-2/pi**2*fsum(e/n**2 for n,e in enumerate(es,1))
    u=.5-4/pi**2*fsum(e/n**2 for n,e in enumerate(es,1) if n%2)
    q=1+2*fsum((-1)**n*e for n,e in enumerate(es,1))
    return dict(right=r,left=l,stored=u,right_power=q)

def three_lump(p,h,t):
    """Exact symmetric 3 equal-capacity chain; includes whole path storage."""
    C=p.capacity_j_k
    G=p.area_m2/(1/h+p.thickness_m/(2*p.conductivity_w_m_k))
    s=G*t/C; e1=exp(-s);e3=exp(-3*s)
    x=(1/3+e1/2+e3/6,1/3-e3/3,1/3-e1/2+e3/6)
    return tuple(p.cold_k+p.delta_k*z for z in x)

def no_path_storage(p,h,t):
    G=p.area_m2/(2/h+p.thickness_m/p.conductivity_w_m_k)
    return pair_exact(p.hot_k,p.cold_k,p.capacity_j_k,p.capacity_j_k,G,t)
