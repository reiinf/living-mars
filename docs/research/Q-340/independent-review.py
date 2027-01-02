#!/usr/bin/env python3
"""Independent Q340 source shortwave energy-partition test.
Checks original netCDF and evaluates prescribed clear-air ray transport using
independent analytical layer and boundary construction; never imports candidate.
"""
from pathlib import Path
import argparse,hashlib,importlib.util,json
import numpy as np
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator
from scipy.special import expn

PINS={
'profile.nc':'d2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f',
'modern-dry-moist.nc':'901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a',
'500hPa-dry-moist.nc':'640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d',
'sun-v0.9.3.txt':'758169155516883c44dbe818721b5ce9b194e3112cd3f2c89e65cc90149ea655',
'independent-review.py':'23c76c7dbcb4b687d68a8576143179901ec77dc58cd6d43194f8354e08a96c83',
}
MU0,ALBEDO=.5,.2
SW_RANGE=(1e4/41666,1e4/2222) # µm
G=3.72
SPECIES_M=np.array([.0440095,.0280134,.01801528])
NA=6.02214076e23
KB=1.380649e-23
CO2=.953

def digest(f): return hashlib.sha256(f.read_bytes()).hexdigest()
def load_data(source,case):
    p=source/'profile.nc'; f=source/('modern-dry-moist.nc' if case=='6hPa' else '500hPa-dry-moist.nc')
    for s in (p,f):assert digest(s)==PINS[s.name]
    with netcdf_file(p,'r',mmap=False) as n:
        arrays=[]
        for kind,unit in [('Press','Pa'),('temp','K'),('h2o','1')]:
            v=n.variables[kind+'.'+case]
            assert v.units.decode()==unit
            if kind=='h2o':
                assert v.long_name.decode()=='H2O volume mixing ratio'
            arrays.append(v.data.astype('float64'))
        P,T,H=arrays
    assert np.all(np.diff(P)<0) and np.all(np.diff(T)<=0) and T[0]==250.
    with netcdf_file(f,'r',mmap=False) as n:
        assert np.array_equal(n.variables['Press'][:],P)
        ref={}
        for tag in ('dry','moist'):
            vals=[]
            for name in ('RadUwFluxSW','RadDwFluxSW'):
                v=n.variables[tag+'_'+name]
                assert v.units.decode()=='W m-2'
                vals.append(v.data.copy())
            u,d=vals
            assert np.all(u>=0) and np.all(d>=0) and np.isclose(u[0],ALBEDO*d[0],rtol=1e-12)
            ref[tag]=(u,d)
    return P,T,H,ref

def partition(P,up,down):
    net=down-up # positive downwards
    ASR=net[-1]; surface=net[0]; absorbs=np.diff(net)
    air=ASR-surface
    def below(q):
        return float(np.interp(np.log(P[0]*q),np.log(P[::-1]),net[::-1])-net[0])
    return {'top_down':float(down[-1]),'top_up':float(up[-1]),'ground_down':float(down[0]),'ground_up':float(up[0]),
        'net_TOA':float(ASR),'air_absorption':float(air),'ground_absorption':float(surface),
        'air_fraction_ASR':float(air/ASR),'energy_closure':float(down[-1]-up[-1]-air-surface),
        'sum_layers_residual':float(sum(absorbs)-air),'minmax_layer_absorption':list(map(float,[min(absorbs),max(absorbs)])),
        'nonpositive_layers':int(sum(absorbs<=0)),
        'air_absorption_below_pfrac':{str(x):below(x) for x in (.9,.5,.1,.01)}}

def differences(a,b):
    keys=['top_down','top_up','ground_down','ground_up','net_TOA','air_absorption','ground_absorption','air_fraction_ASR']
    r={k:a[k]-b[k] for k in keys}
    r['air_absorption_below_pfrac']={k:a['air_absorption_below_pfrac'][k]-b['air_absorption_below_pfrac'][k] for k in a['air_absorption_below_pfrac']}
    return r

def reference(source):
    out={}
    for case in ('6hPa','500hPa'):
        P,T,H,ref=load_data(source,case)
        z={k:partition(P,*v) for k,v in ref.items()}
        for k,r in z.items():
            assert abs(r['energy_closure'])<1e-12 and abs(r['sum_layers_residual'])<1e-12 and r['nonpositive_layers']==0
        # Exact SW+LW boundary budget from same-pair CDF LW fields.
        f=source/('modern-dry-moist.nc' if case=='6hPa' else '500hPa-dry-moist.nc')
        with netcdf_file(f,'r',mmap=False) as n:
            for tag in ('dry','moist'):
                u=n.variables[tag+'_RadUwFluxLW'][:];d=n.variables[tag+'_RadDwFluxLW'][:]
                assert d[-1]==0.
                top=z[tag]['net_TOA']-u[-1]
                ground=z[tag]['ground_absorption']+d[0]-u[0]
                z[tag]['SW_plus_LW_net_positive_in']={'planet_top':float(top),'surface':float(ground),'atmosphere':float(top-ground)}
                z[tag]['closest_native_half']={'pressure':float(P[np.argmin(abs(P-.5*P[0]))]),'bottom_half_absorbed':float((ref[tag][1]-ref[tag][0])[np.argmin(abs(P-.5*P[0]))]-(ref[tag][1]-ref[tag][0])[0])}
        z['wet_minus_dry']=differences(z['moist'],z['dry'])
        r=z['wet_minus_dry']
        r['SW_plus_LW_net_positive_in']={k:z['moist']['SW_plus_LW_net_positive_in'][k]-z['dry']['SW_plus_LW_net_positive_in'][k] for k in z['dry']['SW_plus_LW_net_positive_in']}
        r['fraction_extra_air_absorbed_below_0.5_surface_pressure']=r['air_absorption_below_pfrac']['0.5']/r['air_absorption']
        assert np.isclose(r['net_TOA'],r['ground_absorption']+r['air_absorption'],atol=1e-13)
        out[case]=z
    return out

def slab_response(absorp,scatter):
    # Solve both eigenmodes of the constant-coefficient double ordinate
    # diffuse transport equation analytically, plus exponential direct forcing.
    # This layer solution is independent of the candidate's derivation.
    aτ=absorp+scatter
    ω=np.divide(scatter,aτ,out=np.zeros_like(aτ),where=aτ!=0)
    μ=1/np.sqrt(3);c=1/MU0
    a,b=(1.-ω*.5)/μ,(ω*.5)/μ
    k=np.sqrt(1.-ω)/μ
    q=np.exp(-k*aτ)
    f=np.divide(-np.expm1(-2*k*aτ),2*k,out=aτ.copy(),where=k>0)
    det=q*q+(a+k)*f
    R=b*f/det
    Trans=q/det
    beam=np.exp(-c*aτ)
    # Particular solution proportional to the attenuated direct beam.
    s=ω/(2*MU0)
    den=c*c-(1-ω)/μ**2
    pd=-s*(c+a+b)/den
    pu=s*(c-a-b)/den
    Zd=pd*(beam-Trans)-R*pu*beam
    Zu=pu*(1.-Trans*beam)-R*pd
    assert np.all(R>=0) and np.all(Trans>=0)
    assert np.min(Zd)>=-2e-15 and np.min(Zu)>=-2e-15
    return R,Trans,Zd,Zu,beam

def solve(absorp,scatter,*,albedo=ALBEDO):
    # Top-to-bottom affine elimination: D_i = A_i + Q_i U_i.
    # No matrix product with growing exponential; the bottom boundary is
    # imposed once, then back-substitute to find the up/down interface fluxes.
    # One unit incident horizontal beam. All arrays top→bottom.
    R,T,Sd,Su,Bmul=slab_response(absorp,scatter)
    B=np.concatenate((np.ones_like(Bmul[:1]),np.cumprod(Bmul,axis=0)),axis=0)
    A=np.zeros_like(B);Q=np.zeros_like(B)
    for i,(r,t,sd,su) in enumerate(zip(R,T,Sd,Su)):
        d=1.-r*Q[i]
        assert np.min(d)>0
        A[i+1]=(t*(A[i]+Su[i]*B[i]*Q[i])/d)+sd*B[i]
        Q[i+1]=r+t*t*Q[i]/d
    U=np.zeros_like(B); D=np.zeros_like(B)
    U[-1]=albedo*(A[-1]+B[-1])/(1.-albedo*Q[-1])
    D[-1]=A[-1]+Q[-1]*U[-1]
    for i in range(len(absorp)-1,-1,-1):
        U[i]=(R[i]*A[i]+T[i]*U[i+1]+Su[i]*B[i])/(1.-R[i]*Q[i])
        D[i]=A[i]+Q[i]*U[i]
    net=B+D-U
    air=-np.diff(net,axis=0)
    assert np.min(U)>=-1e-14 and np.min(D)>=-1e-14 and np.min(B)>=0 and np.min(air)>=-1.0e-12
    assert np.max(np.abs(U[-1]-albedo*(B[-1]+D[-1])))<1e-11
    return U,D,B,air

def controls():
    n=4
    def run(absorp,scatter,albedo):
        z=solve(np.asarray(absorp,dtype=float)[:,None],np.asarray(scatter,dtype=float)[:,None],albedo=albedo)
        u,d,b,h=(p[:,0] for p in z)
        return {'reflection':float(u[0]),'surface_absorption':float(d[-1]+b[-1]-u[-1]),'atmospheric_absorption':float(h.sum())}
    result={}
    z=run([0]*n,[0]*n,.2)
    assert np.isclose(z['reflection'],.2) and np.isclose(z['surface_absorption'],.8) and z['atmospheric_absorption']==0.
    result['transparent']=z
    # Only absorption, black ground: every lost beam photon is absorbed in air.
    a=[.1,.4,.7,.2];z=run(a,[0]*n,0)
    assert np.isclose(z['surface_absorption'],np.exp(-sum(a)/MU0)) and z['reflection']==0.
    result['absorption_black']=z
    # Nonblack ground: returning diffuse energy exactly decays at mu_D.
    z=run(a,[0]*n,.2)
    assert np.isclose(z['reflection'],.2*np.exp(-sum(a)*(1/MU0+np.sqrt(3))))
    assert np.isclose(z['surface_absorption'],.8*np.exp(-sum(a)/MU0))
    result['absorption_reflecting']=z
    # Pure conservative Rayleigh: check exact absence of absorbed energy.
    for A in [0.,.2,1.]:
        z=run([0]*n,[.002,.8,2.4,8.2],A)
        assert abs(z['atmospheric_absorption'])<1e-12 and np.isclose(z['reflection']+z['surface_absorption'],1.)
        assert A!=1. or abs(z['reflection']-1.)<1e-12
        result[f'conservative_scattering_albedo_{A}']=z
    # Extinction-heavy cells do not overflow, and tiny cells approach identity.
    z=run([1e-20,1e3,10.,300.],[.001,0.,.0001,500.],.2)
    assert np.isfinite(list(z.values())).all() and np.isclose(sum(z.values()),1.)
    result['opaque_stability']=z
    z=run([0]*n,[.2,2.,100.,1e4],1.)
    assert abs(z['reflection']-1.)<1e-10 and abs(z['atmospheric_absorption'])<1e-10
    result['conservative_thick_mirror']=z
    return result

def spectrum(path,edges,F0):
    assert digest(path)=='7d13a54da72abb285be1a7399991a76fafc41abcf47b1d843f47c62909ff7e59'
    w,flux=np.loadtxt(path,skiprows=9,encoding='latin-1').T
    assert len(w)==2460 and np.all(np.diff(w)>0) and np.all(flux>=0)
    # Independent exact antiderivative of piecewise-linear irradiance.
    dx=np.diff(w);slope=np.diff(flux)/dx
    F=np.r_[0.,np.cumsum(dx*(flux[:-1]+flux[1:])*.5)]
    query=edges*1e3
    k=np.searchsorted(w,query,side='right')-1
    assert np.min(k)>=0 and np.max(k)<len(w)-1
    r=query-w[k]
    ant=F[k]+r*flux[k]+.5*slope[k]*r*r
    integrals=np.diff(ant)
    assert np.all(integrals>0)
    return integrals*F0*MU0/1366.1,float(F[-1]),float(sum(integrals))

def read_prior(q339,q337,co2,water):
    q339_file=q339/'independent-review.py'
    assert digest(q339_file)==PINS[q339_file.name]
    spec=importlib.util.spec_from_file_location('qa339',q339_file)
    prev=importlib.util.module_from_spec(spec); spec.loader.exec_module(prev)
    q=prev.earlier(q337)
    fields=('T','log10P','wavelengths','weights','log10k'); cfields=('T','wavelengths','log10xs')
    carbon=q.read_hdf(co2/'CO2-k.h5',fields,q.PINS['CO2-k.h5'])
    ci=q.read_hdf(co2/'CO2-CO2-CIA.h5',cfields,q.PINS['CO2-CO2-CIA.h5'])
    vapor=q.read_hdf(water/'H2O-k.h5',fields,prev.PIN['H2O-k.h5'])
    pairs={name:q.read_hdf(water/name,cfields,prev.PIN[name]) for name in ('H2O-H2O-CIA.h5','H2O-N2-CIA.h5')}
    return prev,carbon,ci,vapor,pairs

def sw_edges(carbon,ci):
    # Clip the union of Q337 line edges + CIA wavelengths to exact source SW range.
    c=carbon['wavelengths']
    e=np.unique(np.r_[c,ci['wavelengths'][(ci['wavelengths']>c[0])&(ci['wavelengths']<c[-1])]])
    lo,hi=SW_RANGE
    return np.r_[lo,e[(e>lo)&(e<hi)],hi]

def cross_pair(table,T,wl):
    # scipy multidimensional interpolation (linear T, log lambda, log sigma).
    ax=table['wavelengths'];tv=table['T'];mask=(wl>=ax[0])&(wl<=ax[-1])
    f=RegularGridInterpolator((tv,np.log(ax)),table['log10xs'].T)
    query=np.column_stack((np.repeat(T,mask.sum()),np.tile(np.log(wl[mask]),len(T))))
    ans=np.zeros((len(T),len(wl)));ans[:,mask]=10.**f(query).reshape(len(T),mask.sum())
    return ans

def local_optics(carbon,ci,vapor,pairs,p,T,dp,h,e):
    gas=np.column_stack((.953+0*h,.047-h,h))
    M=gas@SPECIES_M
    col=dp[:,None]/G/M[:,None]*NA*1e-4*gas
    density=p[:,None]/(KB*T[:,None])*1e-6*gas
    assert np.allclose((col@SPECIES_M)*1e4/NA,dp/G,rtol=1e-14)
    x=np.sqrt(e[:-1]*e[1:]);index=np.searchsorted(carbon['wavelengths'],x,side='right')-1
    def line(table,N):
        tt=table['T'];pp=table['log10P'];v=table['log10k']
        assert np.all(T>=tt[0]) and np.all(T<=tt[-1])
        q=np.column_stack((T,np.clip(np.log10(p/1e5),pp[0],pp[-1])))
        f=RegularGridInterpolator((tt,pp),v.transpose(1,2,0,3))
        return 10.**f(q)[:,index,:]*N[:,None,None]
    c=line(carbon,col[:,0]);w=line(vapor,col[:,2])
    z= cross_pair(ci,np.maximum(T,200.),x)*(col[:,0]*density[:,0])[:,None]
    s= cross_pair(pairs['H2O-H2O-CIA.h5'],T,x)*(col[:,2]*density[:,2])[:,None]
    f= cross_pair(pairs['H2O-N2-CIA.h5'],T,x)*(col[:,2]*density[:,1])[:,None]
    # Convert reference planetary vertical column optical depth into per-molecule
    # cross-section (cm²). Never apply the old reference planetary tau directly.
    u=1.66053906660e-27
    σbin_c=1.527*x**-4*(1+.013*x**-2)*8.70*44*u/(93*101325)*1e4
    σbin_a=.008569*x**-4*(1+.0113*x**-2+.00013*x**-4)*9.80665*28.9644*u/101325*1e4
    scatter=col[:,0,None]*σbin_c+(col[:,1,None]+.7578*col[:,2,None])*σbin_a
    return c,w,z,s+f,scatter

def sw_flux(c,w,z,part,scatter,weights,solar,paired, *, partial=False, rayleigh=True):
    # Optical arrays bottom-to-top. All same rank pairs kept through whole path.
    if paired:
        ww=(weights[:,None]*weights[None,:]).ravel()
        τ=(c[:,:,:,None]+w[:,:,None,:]).reshape(len(c),len(solar),64)
    else:
        ww=weights;τ=c
    τ+=z[:,:,None]
    if partial:τ+=part[:,:,None]
    sc=np.broadcast_to((scatter if rayleigh else 0.*scatter)[:,:,None],τ.shape)
    U,D,B,A=solve(τ[::-1],sc[::-1])
    # Angle closure is normalized by one incident direct flux for each rank/bin.
    weight=solar[:,None]*ww[None,:]
    U,D,B=(np.sum(a*weight,axis=(1,2))[::-1] for a in (U,D,B))
    # Compare layer-summed heat to independently integrated net flux difference.
    net=B+D-U
    atr=np.sum(A*weight,axis=(1,2))[::-1]
    assert np.max(abs(atr-np.diff(net)))<1e-10
    return U,D+B,D,B,atr

def model(q339,q337,src,opt,wet,solar_file):
    prev,c,ci,w,pairs=read_prior(q339,q337,opt,wet)
    edges=sw_edges(c,ci)
    assert np.array_equal(c['weights'],w['weights'])
    weight=c['weights']/sum(c['weights'])
    out={'spectral_cells':len(edges)-1,'profiles':{}}
    for case,F0 in [('6hPa',588.8),('500hPa',441.6)]:
        P,T,H,reference_arrays=load_data(src,case)
        pedge,p,dp,t,h=prev.native(P,T,H)
        Sun,full,band=spectrum(solar_file,edges,F0)
        base={'solar_whole_spectrum_W_m2':full,'solar_band_normal_W_m2':band,'incident_horizontal_W_m2':float(sum(Sun)),'cases':{}}
        for tag in ('dry','moist'):
            co,wa,cia,pair,sc=local_optics(c,ci,w,pairs,p,t,dp,(h if tag=='moist' else 0*h),edges)
            for scattering,partial in ((True,False),(False,False))+(((True,True),) if tag=='moist' else ()):
                key=tag+('_partial' if partial else ('_full' if scattering else '_no_scatter'))
                U,D,DF,B,A=sw_flux(co.copy(),wa,cia,pair,sc,weight,Sun,tag=='moist',partial=partial,rayleigh=scattering)
                vals=partition(pedge,U,D)
                vals['sum_layers_residual']=float(sum(A)-vals['air_absorption'])
                vals['direct_ground']=float(B[0]);vals['diffuse_ground']=float(DF[0])
                assert abs(vals['energy_closure'])<1e-10 and abs(vals['sum_layers_residual'])<1e-10
                ru,rd=reference_arrays[tag]
                src_net=rd-ru;src_path=src_net[-1]-src_net
                assert np.all(np.isin(P,pedge));ix=np.array([np.flatnonzero(pedge==pi)[0] for pi in P])
                native_net=(D-U)[ix];native_path=native_net[-1]-native_net
                delta_path=native_path-src_path
                vals['native_interface_absorption_residual']={'max_abs':float(np.max(abs(delta_path))),
                   'rms':float(np.sqrt(np.mean(delta_path**2))),
                   'closest_half_pressure':float(P[np.argmin(abs(P-.5*P[0]))]),
                   'bottom_half_absorbed':float(native_net[np.argmin(abs(P-.5*P[0]))]-native_net[0]),
                   'source_bottom_half_absorbed':float(src_net[np.argmin(abs(P-.5*P[0]))]-src_net[0])}
                if scattering and not partial:
                    vals['source_native_cumulative_top_to_bottom']=src_path[::-1].tolist()
                    vals['model_native_cumulative_top_to_bottom']=native_path[::-1].tolist()
                base['cases'][key]=vals
        base['wet_minus_dry']=differences(base['cases']['moist_full'],base['cases']['dry_full'])
        out['profiles'][case]=base
    return out

def check_candidate(qa,path):
    c=json.loads(path.read_text())
    assert c['block']=='Q340'
    assert c['ground_albedo']==.2 and c['mu_direct']==.5 and np.isclose(c['mu_diffuse'],1/np.sqrt(3))
    assert c['sw_cells']==qa['model']['spectral_cells']==86 and c['dry_rank_count']==8 and c['moist_rank_pair_count']==64
    err=[];vert=[];n_cases=0
    def check(a,b,errs=err):
        e=float(np.max(abs(np.asarray(a)-np.asarray(b))))
        assert e<1e-7,(e,a,b)
        errs.append(e)
    bm={'top_down':'incident_top_W_m2','top_up':'reflected_top_W_m2','ground_absorption':'absorbed_surface_W_m2',
       'air_absorption':'absorbed_air_W_m2','net_TOA':'planet_absorbed_W_m2','energy_closure':'closure_W_m2'}
    pm={k:bm[k] for k in ('top_up','ground_absorption','air_absorption')}
    cm={'planet_top':'net_top_into_planet_W_m2','surface':'net_into_surface_W_m2','atmosphere':'net_into_air_W_m2'}
    mode_key={'rayleigh':'_full','no_rayleigh':'_no_scatter','rayleigh_partial_water':'_partial'}
    vv={'max_abs':'max_abs_cumulative_residual_W_m2','rms':'rms_cumulative_residual_W_m2','closest_half_pressure':'pressure_half_split_native_Pa',
       'bottom_half_absorbed':'model_lower_half_absorbed_W_m2','source_bottom_half_absorbed':'source_lower_half_absorbed_W_m2'}
    for p in c['cases']:
        key=p['profile'];ref=qa['reference'][key];mod=qa['model']['profiles'][key];z=mod['cases']
        assert p['live_change_permitted'] is False and p['physical_domain_pass'] is False
        for tag in ('dry','moist'):
            for a,b in bm.items():check(ref[tag][a],p['reference_budget'][tag][b])
            for mode,v in p['modeled'][tag].items():
                n_cases+=1;m=z[tag+mode_key[mode]]
                for a,b in bm.items():check(m[a],v['budget'][b])
                check(m['direct_ground'],v['direct_down_surface_W_m2'])
                check(m['diffuse_ground'],v['diffuse_down_surface_W_m2'])
                check(m['minmax_layer_absorption'][0],v['minimum_native_split_layer_absorption_W_m2'])
                ve=v['vertical'];ri=m['native_interface_absorption_residual']
                for a,b in vv.items():check(ri[a],ve[b])
                if mode=='rayleigh':
                    va=p['primary_vertical_native'][tag]
                    check(m['source_native_cumulative_top_to_bottom'],va['source_native_cumulative_W_m2'],vert)
                    check(m['model_native_cumulative_top_to_bottom'],va['model_native_cumulative_W_m2'],vert)
                ex=np.array([m[k]-ref[tag][k] for k in pm])
                for i,(k,b) in enumerate(pm.items()):
                    check(ex[i],v['signed_reference_error_W_m2'][b])
                assert v['all_three_absolute_errors_within5']==bool(max(abs(ex))<=5.)
        for k,r in p['paired'].items():
            wet=z['moist'+mode_key[k]]
            dry=z['dry'+mode_key[k if 'partial' not in k else 'rayleigh']]
            d=differences(wet,dry);e=[d[n]-ref['wet_minus_dry'][n] for n in pm]
            for i,(n,b) in enumerate(pm.items()):
                check(d[n],r['moist_minus_dry_W_m2'][b]);check(e[i],r['paired_error_W_m2'][b])
            assert r['all_three_paired_errors_within5']==bool(max(abs(np.array(e)))<=5.)
        for case in ('dry','moist','moist_minus_dry'):
            qa_case='wet_minus_dry' if case=='moist_minus_dry' else case
            for k,v in cm.items():check(ref[qa_case]['SW_plus_LW_net_positive_in'][k],p['reference_combined_SW_LW_into_reservoirs'][case][v])
        for a,b in pm.items():check(ref['wet_minus_dry'][a],p['reference_moist_minus_dry_W_m2'][b])
        check(mod['incident_horizontal_W_m2'],p['candidate_incident_top_W_m2'])
    assert n_cases==10 and len(vert)==8
    print(f'PASS: {n_cases} independent candidate states, {len(err)} scalar checks (max error {max(err):.3g} W/m2 or Pa); {len(vert)} arrays of original native-interface cumulative heating (max error {max(vert):.3g} W/m2).')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--netcdf',type=Path,required=True)
    a.add_argument('--write',type=Path);a.add_argument('--q339',type=Path);a.add_argument('--q337',type=Path);a.add_argument('--optical',type=Path);a.add_argument('--water',type=Path);a.add_argument('--solar',type=Path);a.add_argument('--candidate',type=Path);args=a.parse_args()
    out={'block':'Q340','reference':reference(args.netcdf),'controls':controls()}
    if args.q339:out['model']=model(args.q339,args.q337,args.netcdf,args.optical,args.water,args.solar)
    if args.candidate:check_candidate(out,args.candidate)
    if args.write:args.write.write_text(json.dumps(out,indent=2)+'\n')
    if not args.candidate:print(json.dumps(out,indent=2))
