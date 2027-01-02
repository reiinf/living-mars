"""Independent minimal LTE nonscattering slab. Not the Photochem implementation."""
import numpy as np
from hdf import require
NA=6.02214076e23
KB=1.380649e-23
H=6.62607015e-34
CL=299792458.
SIG=5.670374419e-8
G=3.72
X=.953
M=X*.0440095+(1-X)*.0280134
MODES={'no_cold':0.,'clamp_200K':1.,'double_clamp_stress':2.}
def indices(axis,y):
    # Linear interpolants including exact endpoints; caller guards/clamps explicitly.
    i=np.searchsorted(axis,y,side='right')-1
    i=np.clip(i,0,len(axis)-2)
    a=(y-axis[i])/(axis[i+1]-axis[i])
    require(np.all(a>=-1.e-12) and np.all(a<=1+1.e-12),'outside interpolation')
    return i,np.clip(a,0.,1.)
def pressure_grid(f,n):
    p=np.asarray(f['P_bottom_to_top_Pa']);t=np.asarray(f['T_interface_bottom_to_top_K'])
    require(np.all(np.diff(p)<0) and np.all(np.diff(t)<=0) and t[0]==250.,'unsupported source T/P shape')
    edges=np.geomspace(p[0],p[-1],n+1)
    cuts=[]
    for a,b,ta,tb in zip(p[:-1],p[1:],t[:-1],t[1:]):
        if ta>200>tb:
            cuts.append(float(np.exp(np.log(a)+(200-ta)/(tb-ta)*np.log(b/a))))
        if ta==200:cuts.append(float(a))
    edges=np.unique(np.r_[edges,cuts])[::-1]
    require(len(cuts)==1,'unexpected cold-domain crossing count')
    centers=np.sqrt(edges[:-1]*edges[1:])
    tmid=np.interp(np.log(centers),np.log(p[::-1]),t[::-1])
    dp=edges[:-1]-edges[1:]
    N=X*dp/G/M*NA/1.e4
    density=X*centers/(KB*tmid)/1.e6
    require(np.all(N>0) and np.all(density>0),'hydrostatic stock')
    return dict(edges=edges,P=centers,T=tmid,dp=dp,N=N,density=density,crossing=cuts[0])
def spectral_grid(k,c):
    wav=k['wavelengths'];cax=c['wavelengths']
    edges=np.unique(np.r_[wav,cax[(cax>wav[0])&(cax<wav[-1])]])
    mid=np.sqrt(edges[:-1]*edges[1:])
    parent=np.searchsorted(wav,mid,side='right')-1
    require(np.all(parent>=0) and np.all(parent<len(wav)-1),'sub-bin mapping')
    return dict(edges=edges,mid=mid,parent=parent)
def planck_bins(edges_um,T,n=8):
    T=np.atleast_1d(np.asarray(T,dtype=float))
    require(np.all(T>0) and np.all(np.diff(edges_um)>0),'planck input')
    a=np.log(edges_um[:-1]*1.e-6);b=np.log(edges_um[1:]*1.e-6)
    x,w=np.polynomial.legendre.leggauss(n)
    z=np.exp((a+b)[:,None]/2+(b-a)[:,None]/2*x)
    hnu=H*CL/(KB*T[:,None,None]*z[None,:,:])
    # Stable 1/expm1(x) across the entire thermal domain; dλ=λ dlogλ.
    occupation=np.exp(-hnu)/(-np.expm1(-hnu))
    val=2*np.pi*H*CL**2/z[None,:,:]**4*occupation
    return (val@w)*(b-a)[None,:]/2
def optical_depths(k,c,pr,sp):
    T=pr['T'];P=pr['P'];w=sp['mid']
    require(T.min()>=k['T'][0] and T.max()<=k['T'][-1],'unsupported line temperature')
    lp=np.log10(P/1.e5)
    clamped=np.clip(lp,k['log10P'][0],k['log10P'][-1])
    ti,tx=indices(k['T'],T);pi,px=indices(k['log10P'],clamped)
    # Advanced arrays are band x layer x rank. Retain the supplied rank order.
    z=k['log10k']
    y=(1-tx)[None,:,None]*((1-px)[None,:,None]*z[:,ti,pi,:]+px[None,:,None]*z[:,ti,pi+1,:])+tx[None,:,None]*((1-px)[None,:,None]*z[:,ti+1,pi,:]+px[None,:,None]*z[:,ti+1,pi+1,:])
    # Holding a given line rank correlated across the column, copied per sub-bin.
    line=(10.**y[sp['parent'],:,:]).transpose(1,0,2)*pr['N'][:,None,None]
    Tc=np.maximum(T,c['T'][0]);require(Tc.max()<=c['T'][-1],'unsupported hot CIA T')
    j,jx=indices(c['T'],Tc)
    valid=(w>=c['wavelengths'][0])&(w<=c['wavelengths'][-1])
    ci,cx=indices(np.log(c['wavelengths']),np.log(w[valid]))
    v=c['log10xs']
    c0=(1-cx)[:,None]*v[ci[:,None],j[None,:]]+cx[:,None]*v[(ci+1)[:,None],j[None,:]]
    c1=(1-cx)[:,None]*v[ci[:,None],(j+1)[None,:]]+cx[:,None]*v[(ci+1)[:,None],(j+1)[None,:]]
    logxs=c0*(1-jx)[None,:]+c1*jx[None,:]
    sigma=np.zeros((len(T),len(w)))
    sigma[:,valid]=(10.**logxs).T
    cia=sigma*pr['N'][:,None]*pr['density'][:,None]
    require(np.isfinite(line).all() and np.isfinite(cia).all() and np.all(line>=0) and np.all(cia>=0),'bad optical depths')
    return line,cia,T<200.,lp!=clamped,~valid
def radiance_boundary(tau,F,Fsurface,rankw,nmu=4):
    # F = πB bin flux. U and D carry π-scaled ray intensities, not angular averages.
    require(tau.ndim==3 and F.shape==tau.shape[:2] and len(Fsurface)==tau.shape[1] and len(rankw)==tau.shape[2],'transfer shapes')
    x,w=np.polynomial.legendre.leggauss(nmu);mu=(x+1.)/2.;ww=w*mu
    require(abs(ww.sum()-1.)<1.e-14,'hemispheric weights')
    net_edges=np.zeros(tau.shape[0]+1)
    Ubin=np.zeros(tau.shape[1]);Dbin=np.zeros_like(Ubin)
    # Stable attenuation on all spectral and rank slots, independent quadrature over μ.
    for a,b in zip(mu,ww):
        A=-np.expm1(-tau/a);tr=np.exp(-tau/a)
        u=np.broadcast_to(Fsurface[:,None],tau.shape[1:]).copy()
        e=np.zeros(tau.shape[0]+1)
        e[0]=np.sum(u*rankw)
        for i in range(len(tau)):
            u=tr[i]*u+A[i]*F[i,:,None]
            e[i+1]=np.sum(u*rankw)
        Ubin+=b*(u@rankw)
        d=np.zeros_like(u)
        for i in range(len(tau)-1,-1,-1):
            d=tr[i]*d+A[i]*F[i,:,None]
            e[i]-=np.sum(d*rankw)
        Dbin+=b*(d@rankw);net_edges+=b*e
    O=float(Ubin.sum());D=float(Dbin.sum());surface=float(Fsurface.sum())
    convergence=float(np.diff(net_edges).sum())
    require(min(O,D,surface)>=0 and np.isfinite(net_edges).all(),'negative or nonfinite boundary flux')
    return dict(OLR_W_m2=O,down_surface_W_m2=D,up_surface_W_m2=surface,down_top_W_m2=0.,
      net_divergence_W_m2=convergence,boundary_flux_identity_residual_W_m2=convergence-(O-(surface-D)))
def controls():
    e=np.geomspace(.1,10000.,81);T=np.array([167.,200.,250.])
    F=planck_bins(e,T)
    err=float(np.max(abs(F.sum(axis=1)-SIG*T**4)))
    require(err<1.e-4,'thermal Planck quadrature')
    s=np.array([10.,30.]);rank=np.array([.3,.7]);F=np.tile(s,(2,1));shape=(2,2,2)
    zero=radiance_boundary(np.zeros(shape),F,s,rank)
    require(abs(zero['OLR_W_m2']-40)<1.e-12 and zero['down_surface_W_m2']==0.,'transparent boundary')
    tau=np.full(shape,.7);res=radiance_boundary(tau,F,s,rank)
    mu,w=np.polynomial.legendre.leggauss(4);mu=(mu+1)/2.
    expect=40*np.sum(w*mu*(-np.expm1(-1.4/mu)))
    require(abs(res['OLR_W_m2']-40)<1.e-12 and abs(res['down_surface_W_m2']-expect)<1.e-12,'isothermal attenuation law')
    opaque=radiance_boundary(np.full(shape,1.e9),np.array([[2.,3.],[4.,5.]]),s,rank)
    require(abs(opaque['OLR_W_m2']-9)<1.e-12 and abs(opaque['down_surface_W_m2']-5)<1.e-12,'opaque boundary')
    return dict(max_Planck_bin_total_minus_sigmaT4_W_m2=err,transparent=zero,
        isothermal=res,isothermal_expected_down_W_m2=float(expect),opaque=opaque)
def profile(k,c,sp,f,n):
    pr=pressure_grid(f,n);line,cia,cold,pclamp,missing=optical_depths(k,c,pr,sp)
    F=planck_bins(sp['edges'],pr['T']);S=planck_bins(sp['edges'],[f['surface_K']])[0]
    rank=k['weights']/k['weights'].sum()
    blackerr=float(S.sum()-SIG*f['surface_K']**4)
    require(abs(blackerr)<1.e-4,'source surface Planck integral')
    out={}
    for name,q in MODES.items():
        factor=np.where(cold,q,1.)
        tau=line+cia[:,:,None]*factor[:,None,None]
        r=radiance_boundary(tau,F,S,rank)
        r.update(abs_OLR_reference_error_W_m2=abs(r['OLR_W_m2']-f['source_dry_OLR_W_m2']),
          abs_down_reference_error_W_m2=abs(r['down_surface_W_m2']-f['source_dry_down_surface_W_m2']))
        out[name]=r
    a,b,d=[out[k0] for k0 in MODES]
    require(a['OLR_W_m2']>=b['OLR_W_m2']-1.e-9>=d['OLR_W_m2']-2.e-9,'cold CIA nonmonotone OLR')
    require(a['down_surface_W_m2']<=b['down_surface_W_m2']+1.e-9<=d['down_surface_W_m2']+2.e-9,'cold CIA nonmonotone downLW')
    return dict(requested_log_layers=n,actual_layers=len(cold),cold_layers=int(cold.sum()),cold_pressure_mass_fraction=float(pr['dp'][cold].sum()/pr['dp'].sum()),
      line_P_clamped_layers=int(pclamp.sum()),line_P_clamped_mass_fraction=float(pr['dp'][pclamp].sum()/pr['dp'].sum()),
      inserted_T200_boundary_Pa=float(pr['crossing']),top_Pa=float(pr['edges'][-1]),surface_Pa=float(pr['edges'][0]),
      mass_mean_K=float(pr['dp']@pr['T']/pr['dp'].sum()),column_mass_kg_m2=float(pr['dp'].sum()/G),
      spectral_subbins=len(sp['mid']),CIA_outside_spectral_subbins=int(missing.sum()),
      surface_black_flux_outside_CIA_wavelength_support_W_m2=float(S[missing].sum()),
      surface_finite_bins_black_residual_W_m2=blackerr,
      summed_clamp_cold_tau_by_subbin_max=float(cia[cold].sum(axis=0).max()),
      summed_clamp_warm_tau_by_subbin_max=float(cia[~cold].sum(axis=0).max()),
      modes=out,cold_range_OLR_W_m2=a['OLR_W_m2']-d['OLR_W_m2'],
      cold_range_down_LW_W_m2=d['down_surface_W_m2']-a['down_surface_W_m2'])
