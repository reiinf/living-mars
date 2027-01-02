#!/usr/bin/env python3
"""Independent Q337 fixed-profile rank-column audit (not Photochem/Clima runtime)."""
from pathlib import Path
import argparse,ctypes as C,ctypes.util as U,hashlib,json
import numpy as np
from scipy.special import expn

PINS={'CO2-k.h5':'3af1ca7d40eb3a89842c9cf012fb2b80ba1dfab3616f1c9673ccee6408391a6d',
      'CO2-CO2-CIA.h5':'0cde97a34609831c1c30a903aeef57094372f3c31b251acb85511cf5f46c7ad6'}
FIX_PIN='41a6884b9823f485ed8d7b088b66f950c6e7c7d0e94a10dbaddcf374129138fa'
M=.0432576833
KB=1.380649e-23
NA=6.02214076e23
G=3.72
X=.953
SIG=5.670374419e-8
HC_KB_MICRON=6.62607015e-34*299792458./KB*1e6

def read_hdf(p,names,pin):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==pin
    h=C.CDLL(U.find_library('hdf5_serial')); l=C.CDLL(U.find_library('hdf5_serial_hl'))
    hid=C.c_longlong; hs=C.c_ulonglong
    def sig(lib,name,restype,argtypes):
        f=getattr(lib,name);f.restype=restype;f.argtypes=argtypes;return f
    op=sig(h,'H5Fopen',hid,[C.c_char_p,C.c_uint,hid])
    cl=sig(h,'H5Fclose',C.c_int,[hid])
    nd=sig(l,'H5LTget_dataset_ndims',C.c_int,[hid,C.c_char_p,C.POINTER(C.c_int)])
    info=sig(l,'H5LTget_dataset_info',C.c_int,[hid,C.c_char_p,C.POINTER(hs),C.POINTER(C.c_int),C.POINTER(C.c_size_t)])
    rd=sig(l,'H5LTread_dataset_double',C.c_int,[hid,C.c_char_p,C.POINTER(C.c_double)])
    f=op(str(p).encode(),0,0); assert f>0
    out={}
    try:
        for name in names:
            b=name.encode(); n=C.c_int(); assert nd(f,b,C.byref(n))>=0
            ds=(hs*n.value)(); typ=C.c_int(); size=C.c_size_t()
            assert info(f,b,ds,C.byref(typ),C.byref(size))>=0
            a=np.empty(tuple(ds),dtype='float64')
            assert rd(f,b,a.ctypes.data_as(C.POINTER(C.c_double)))>=0
            assert np.all(np.isfinite(a))
            out[name]=a
    finally:
        assert cl(f)>=0
    return out

def load(inp,fixture):
    k=read_hdf(inp/'CO2-k.h5',('T','log10P','wavelengths','weights','log10k'),PINS['CO2-k.h5'])
    ci=read_hdf(inp/'CO2-CO2-CIA.h5',('T','wavelengths','log10xs'),PINS['CO2-CO2-CIA.h5'])
    assert k['log10k'].shape==(80,34,19,8) and ci['log10xs'].shape==(548,11)
    assert np.all(np.diff(k['T'])>0) and np.all(np.diff(k['log10P'])>0)
    assert np.all(np.diff(k['wavelengths'])>0) and np.all(np.diff(ci['wavelengths'])>0)
    assert np.all(k['weights']>0) and abs(sum(k['weights'])-1)<1e-6
    assert np.all(np.diff(k['log10k'],axis=-1)>=0)  # supplied ranks ordered within each native band/T/P
    assert ci['T'][0]==200. and ci['T'][-1]==700.
    blob=fixture.read_bytes();assert hashlib.sha256(blob).hexdigest()==FIX_PIN
    data=json.loads(blob);assert data['only_cross_model_reference'] is True
    return k,ci,data['profiles']

def split(p,n):
    P=np.asarray(p['P_bottom_to_top_Pa']);T=np.asarray(p['T_interface_bottom_to_top_K'])
    assert np.all(np.diff(P)<0) and np.all(np.diff(T)<=0) and P[0]>P[-1]>0
    crossings=[]
    for a,b,ta,tb in zip(P[:-1],P[1:],T[:-1],T[1:]):
        if ta==200.:crossings.append(a)
        if ta>200.>tb:
            crossings.append(float(np.exp(np.log(a)+(200.-ta)/(tb-ta)*np.log(b/a))))
    assert len(crossings)==1
    ed=np.array(sorted(set(np.geomspace(P[0],P[-1],n+1)).union(crossings),reverse=True))
    pc=np.sqrt(ed[:-1]*ed[1:]); tc=np.interp(np.log(pc),np.log(P[::-1]),T[::-1])
    dP=ed[:-1]-ed[1:]
    # Molecule column follows hydrostatics; CIA midpoint uses actual density, not 200 K density.
    N=X*NA*dP/(G*M*1e4)
    density=X*pc/(KB*tc*1e6)
    assert abs(sum(N)-X*NA*(P[0]-P[-1])/(G*M*1e4))/sum(N)<1e-13
    assert abs(sum(dP[tc<200])/(P[0]-P[-1])-p['source_below_200K_CIA_mass_fraction'])<1e-12
    return ed,pc,tc,N,density

def interp_index(axis,v):
    v=np.clip(v,axis[0],axis[-1])
    i=np.clip(np.searchsorted(axis,v,side='right')-1,0,len(axis)-2)
    a=(v-axis[i])/(axis[i+1]-axis[i])
    return i,a
def optics(k,ci,pc,t,N,density,*,lin_lambda=False):
    # Each k bin is split at every native CIA wavelength node in its range.
    ke=k['wavelengths']; ce=ci['wavelengths']
    e=np.unique(np.r_[ke,ce[(ce>ke[0])&(ce<ke[-1])]])
    lm=np.sqrt(e[:-1]*e[1:]); b=np.searchsorted(ke,lm,side='right')-1
    iT,a=interp_index(k['T'],t)
    iP,z=interp_index(k['log10P'],np.log10(pc/1e5))
    arr=k['log10k']
    # Uninterpolated shape k native bands, layer, rank. P axis total pressure bar.
    ta=a[:,None]; pa=z[:,None]
    lk=((1-ta)[None,:,:]*(1-pa)[None,:,:]*arr[:,iT,iP,:]+
            ta[None,:,:]*(1-pa)[None,:,:]*arr[:,iT+1,iP,:]+
            (1-ta)[None,:,:]*pa[None,:,:]*arr[:,iT,iP+1,:]+
            ta[None,:,:]*pa[None,:,:]*arr[:,iT+1,iP+1,:])
    line=np.power(10.,lk[b].transpose(1,0,2))*N[:,None,None]
    # CIA k table uses log10 sigma [cm5/molecule2]. Chosen log-lambda interpolation is not vendor remap.
    lt,tf=interp_index(ci['T'],t)
    ax=ce if lin_lambda else np.log(ce)
    xx=lm if lin_lambda else np.log(lm)
    il,lf=interp_index(ax,xx)
    c=ci['log10xs']
    l0=(1-lf)[:,None]*c[il[:,None],lt[None,:]]+lf[:,None]*c[il[:,None]+1,lt[None,:]]
    l1=(1-lf)[:,None]*c[il[:,None],lt[None,:]+1]+lf[:,None]*c[il[:,None]+1,lt[None,:]+1]
    sigma=np.power(10.,((1-tf)[None,:]*l0+tf[None,:]*l1).T)
    sigma[:,lm<ce[0]]=0.
    cia=sigma*(density*N)[:,None]
    assert np.all(np.isfinite(line)) and np.all(line>=0) and np.all(np.isfinite(cia)) and np.all(cia>=0)
    return e,line,cia,b

def planck(edges,T):
    # Independent dimensionless-integral quadrature, not vendor or model GL8 log-lambda.
    # B flux = sigma T^4*(15/pi^4)*int x^3/(exp(x)-1) dx.
    T=np.atleast_1d(T)
    low=HC_KB_MICRON/T[:,None]/edges[1:]
    high=HC_KB_MICRON/T[:,None]/edges[:-1]
    nodes,w=np.polynomial.legendre.leggauss(32)
    x=(low+high)[:,:,None]/2+(high-low)[:,:,None]/2*nodes
    integrand=x*x*x*np.exp(-x)/(-np.expm1(-x))
    y=np.sum(w*integrand,axis=2)*(high-low)/2*SIG*T[:,None]**4*15/np.pi**4
    assert np.all(np.isfinite(y)) and np.all(y>=0)
    return y

def transmit(t,angular):
    if angular=='exact':return 2*expn(3,t)
    if angular=='GL4':
        nodes,w=np.polynomial.legendre.leggauss(4); mu=(nodes+1)/2
        ans=np.zeros_like(t)
        for m,a in zip(mu,w*mu):ans+=a*np.exp(-t/m)
        return ans
    raise AssertionError
def flux(tau,F,F0,weights,angular):
    # Analytic telescoping of layer source function in positive upward/downward paths.
    # K(tau)=2 E3(tau) or normalized 4-angle approximation; rank stays vertically aligned.
    below=np.cumsum(tau,axis=0)
    above=np.flip(np.cumsum(np.flip(tau,axis=0),axis=0),axis=0)
    Kb=transmit(below,angular);Ka=transmit(above,angular)
    one=np.ones_like(tau[:1])
    db=np.concatenate((one,Kb[:-1]),axis=0)-Kb
    da=np.concatenate((Ka[1:],one),axis=0)-Ka
    assert np.min(db)>=-1e-12 and np.min(da)>=-1e-12
    U=F0[:,None]*Ka[0]+np.sum(F[:,:,None]*da,axis=0)
    D=np.sum(F[:,:,None]*db,axis=0)
    return float(np.sum(U*weights)),float(np.sum(D*weights))

def controls():
    F=np.array([[7.,13.]]*3);F0=F[0];w=np.array([.25,.75])
    for ang in ('GL4','exact'):
        z=np.zeros((3,2,2))
        u,d=flux(z,F,F0,w,ang);assert abs(u-20)<1e-12 and abs(d)<1e-12
        z[:]=.75
        u,d=flux(z,F,F0,w,ang); assert abs(u-20)<1e-12
        expected=20*(1-float(transmit(np.asarray(2.25),ang)))
        assert abs(d-expected)<1e-12
        F=np.array([[7.,13.],[5.,7.],[2.,3.]])
        z[:]=1e4
        u,d=flux(z,F,F0,w,ang);assert abs(u-5)<1e-12 and abs(d-20)<1e-12
        F=np.array([[7.,13.]]*3)

def calculate(k,ci,p,n):
    eP,pc,t,N,density=split(p,n)
    e,line,cia,b=optics(k,ci,pc,t,N,density)
    weights=k['weights']/sum(k['weights'])
    F=planck(e,t); F0=planck(e,np.array([p['surface_K']]))[0]
    assert abs(sum(F0)-SIG*p['surface_K']**4)<.001
    out=[]
    for fac in (0.,1.,2.):
        tau=line+cia[:,:,None]*np.where(t<200.,fac,1.)[:,None,None]
        u,d=flux(tau,F,F0,weights,'GL4')
        z=dict(profile=p['profile'],n=n,layers=len(t),subbins=len(e)-1,cold_factor=fac,OLR_W_m2=u,downLW_W_m2=d,
               up_surface_W_m2=float(sum(F0)),tau_cia_max=float(np.max(cia)),cold_layers=int(sum(t<200.)),
               pressure_clamped_layers=int(sum(pc<.1)),pressure_clamped_mass_fraction=float(np.sum((eP[:-1]-eP[1:])[pc<.1])/np.sum(eP[:-1]-eP[1:])),
               summed_cold_tau_max=float(np.max(np.sum(cia[t<200.],axis=0))),summed_warm_tau_max=float(np.max(np.sum(cia[t>=200.],axis=0))),reference_OLR=p['source_dry_OLR_W_m2'],reference_down=p['source_dry_down_surface_W_m2'])
        if n==256:
            z['exact_angle_OLR_W_m2'],z['exact_angle_down_W_m2']=flux(tau,F,F0,weights,'exact')
        out.append(z)
    assert all(out[i+1]['OLR_W_m2']<=out[i]['OLR_W_m2']+1e-9 and out[i+1]['downLW_W_m2']>=out[i]['downLW_W_m2']-1e-9 for i in range(2))
    return out


def remap_compare(k,ci,p,n=256):
    # A separate representation diagnostic: native-band average of log10 sigma by dλ,
    # matching the documented table remap concept, not full vendor radiation runtime.
    _,pc,t,N,nd=split(p,n)
    e,line,cia,b=optics(k,ci,pc,t,N,nd)
    ke=k['wavelengths']; ce=ci['wavelengths']; lt,tf=interp_index(ci['T'],t)
    ix,a=interp_index(ce,e); c=ci['log10xs']
    l0=(1-a)[:,None]*c[ix[:,None],lt[None,:]]+a[:,None]*c[ix[:,None]+1,lt[None,:]]
    l1=(1-a)[:,None]*c[ix[:,None],lt[None,:]+1]+a[:,None]*c[ix[:,None]+1,lt[None,:]+1]
    ell=((1-tf)[None,:]*l0+tf[None,:]*l1).T
    # Below native minimum, use its negligible constant padding; not a new low-lambda measurement.
    weighted=(ell[:,:-1]+ell[:,1:])/2*np.diff(e)[None,:]
    logbar=np.column_stack([np.sum(weighted[:,b==j],axis=1)/(ke[j+1]-ke[j]) for j in range(len(ke)-1)])
    kfirst=[np.flatnonzero(b==j)[0] for j in range(len(ke)-1)]
    tau=line[:,kfirst,:]+np.power(10.,logbar)[:,:,None]*(nd*N)[:,None,None]
    F=planck(ke,t);F0=planck(ke,np.array([p['surface_K']]))[0]
    u,d=flux(tau,F,F0,k['weights']/sum(k['weights']),'GL4')
    return {'profile':p['profile'],'native_band_logsigma_mean_OLR_W_m2':u,'native_band_logsigma_mean_down_W_m2':d,'cold_factor':1.}


def validate(candidate,results):
    d=json.loads(candidate.read_text())
    assert d['block']=='Q337' and d['independent_stand_not_vendor_runtime'] is True
    assert d['protocol_sha256']=='9924de9062b2c9b87ef81216267f2d4aaee4029dfaad43e6c8dd6d9067a779f1'
    assert d['q336_fixture_sha256']==FIX_PIN and d['external_optical_input_pins']==PINS
    assert d['g_constant_m_s2']==3.72 and d['co2_vmr']==.953 and d['molar_mass_kg_mol']==M
    assert d['spectral_subbins']==607 and abs(sum(d['rank_weights_normalized'])-1)<1e-12
    lookup={(r['profile'],r['n'],r['cold_factor']):r for r in results}
    factors={'no_cold':0.,'clamp_200K':1.,'double_clamp_stress':2.}
    errors=[]; continuous=[]; checks=0
    for p in d['profiles']:
        key=p['profile']
        assert p['full_optical_domain_supported'] is False
        assert p['full_Q336_gate_pass'] is False and p['dense_followon_permitted'] is False
        for n,nm in ((128,'coarse'),(256,'fine')):
            c=p[nm];rr=lookup[key,n,1.]
            assert c['actual_layers']==rr['layers'] and c['cold_layers']==rr['cold_layers'] and c['spectral_subbins']==rr['subbins']
            assert c['line_P_clamped_layers']==rr['pressure_clamped_layers']
            for a,b in [('line_P_clamped_mass_fraction','pressure_clamped_mass_fraction'),
                        ('summed_clamp_cold_tau_by_subbin_max','summed_cold_tau_max'),
                        ('summed_clamp_warm_tau_by_subbin_max','summed_warm_tau_max')]:
                assert abs(c[a]-rr[b])<1e-7,(key,n,a,c[a],rr[b])
            for mode,f in factors.items():
                z=c['modes'][mode];r=lookup[key,n,f]
                checks+=1
                for a,b in [('OLR_W_m2','OLR_W_m2'),('down_surface_W_m2','downLW_W_m2'),('up_surface_W_m2','up_surface_W_m2')]:
                    e=abs(z[a]-r[b]); errors.append(e);assert e<1e-6,(key,n,mode,a,e)
                assert z['down_top_W_m2']==0.
                assert abs(z['net_divergence_W_m2']-(z['OLR_W_m2']-(z['up_surface_W_m2']-z['down_surface_W_m2'])))<1e-7
                if n==256:
                    continuous.extend([abs(r['OLR_W_m2']-r['exact_angle_OLR_W_m2']),abs(r['downLW_W_m2']-r['exact_angle_down_W_m2'])])
                    coarse=lookup[key,128,f]
                    change=max(abs(coarse['OLR_W_m2']-r['OLR_W_m2']),abs(coarse['downLW_W_m2']-r['downLW_W_m2']))
                    near=max(abs(r['OLR_W_m2']-r['reference_OLR']),abs(r['downLW_W_m2']-r['reference_down']))<=5.
                    assert p['coarse_fine'][mode]['numerical_reference_screen_both_within5_on_fine']==near
                    assert p['coarse_fine'][mode]['resolution_screen_both_within1']==(change<=1.)
        assert p['all_fine_conditional_both_within5'] is True
        assert p['all_refinement_both_within1']==(key=='6hPa')
    ctrl=d['control']
    assert ctrl['transparent']['OLR_W_m2']==40 and ctrl['transparent']['down_surface_W_m2']==0
    assert abs(ctrl['isothermal']['down_surface_W_m2']-40*(1-float(transmit(np.asarray(1.4),'GL4'))))<1e-12
    assert ctrl['opaque']['OLR_W_m2']==9 and abs(ctrl['opaque']['down_surface_W_m2']-5)<1e-12
    assert checks==12
    print(f"PASS: {checks} complete independent stand trajectories, max boundary disagreement {max(errors):.3g} W/m²; max GL4 vs continuous E3 {max(continuous):.6f} W/m²; dense downLW fails 1W convergence, no full-domain clearance.")

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--optical-input',type=Path,required=True)
    a.add_argument('--fixture',type=Path,required=True)
    a.add_argument('--candidate',type=Path,default=Path(__file__).resolve().with_name('results.json'))
    args=a.parse_args()
    k,ci,profiles=load(args.optical_input,args.fixture)
    controls()
    results=[r for p in profiles for n in (128,256) for r in calculate(k,ci,p,n)]
    validate(args.candidate,results)
    print(json.dumps(results,indent=2))
    print(json.dumps(remap_compare(k,ci,profiles[-1]),indent=2))

