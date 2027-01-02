"""Q339: fixed-profile two-gas longwave radiation. No live climate code or network."""
from pathlib import Path
import argparse, hashlib, importlib.util, json, sys
import numpy as np
from scipy.io import netcdf_file

HERE = Path(__file__).resolve().parent
BASE = 'ea4d958b82fccb8d9a47b0f55f7b3054e9386f0b'
PINS = {
 'protocol': 'ffb0278d7990d9c9f47ed624d321c0ef9e481831496c920d1a52ef1ead27e107',
 'SUPPLEMENT.md':'7b361fedc1ab5bc13d8dbf49cd6cc623991d19decfdbf0d75e92711a803a0537',
 'H2O-H2O-CIA.h5':'40bbc31bf1b85734fe691fc3a343f55a560e6195268efc5c99e5ae5a21383e76',
 'H2O-N2-CIA.h5':'9e30d6dba802c1467b3ca6ad6c3823f73136de6d2493341cf84a9953c27db755',
 'fixture.json': '41a6884b9823f485ed8d7b088b66f950c6e7c7d0e94a10dbaddcf374129138fa',
 'hdf.py': '05e576574bbe3d924d019bc807af30c3951f53f38f80c065cbf45e4030d3428b',
 'transfer.py': '5613c344b430767b1147a4bab508d38ee463013092d309baf850cb0c3dce4b96',
 'Q338/run.py': '98333b95e40e17256f064ba65ce9908b93f806f9c1552367b8b4f5b34d93495c',
 'Q338/results.json': '27c6ae523c5acb4c52203e06ae1c190e1ea58758b6b2bfbbeca4f7b81c3c3a72',
 'H2O-k.h5': '58d3a255175ddff572ed8f1c68c856769197cc10ff374072a7f29198e9015075',
 'profile.nc': 'd2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f',
 'modern-dry-moist.nc': '901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a',
 '500hPa-dry-moist.nc': '640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d'}
FLUX = ('OLR_W_m2','down_surface_W_m2')
MC, MN, MW = .0440095, .0280134, .01801528
XC = .953
MODES = ('no_cold','clamp_200K','double_clamp_stress')

def need(v, msg):
    if not v: raise AssertionError(msg)

def checked(path,key=None):
    raw=Path(path).read_bytes()
    need(hashlib.sha256(raw).hexdigest()==PINS[key or Path(path).name], 'pin mismatch: '+str(path))
    return raw

def ncvar(ff, name, units):
    v=ff.variables[name]
    need(v.units==units, 'NetCDF units changed '+name)
    arr=np.array(v.data, dtype=float, copy=True)
    need(arr.ndim==1 and np.isfinite(arr).all(), 'bad source field '+name)
    return arr

def source_data(q89, label, file, f):
    for name in ('profile.nc',file): checked(q89/name)
    with netcdf_file(q89/'profile.nc','r',mmap=False) as ff:
        p=ncvar(ff,'Press.'+label,b'Pa');temp=ncvar(ff,'temp.'+label,b'K')
        vap=ncvar(ff,'h2o.'+label,b'1')
        need(b'volume mixing ratio' in ff.variables['h2o.'+label].long_name.lower(), 'not a VMR')
    need(np.array_equal(p,f['P_bottom_to_top_Pa']) and np.array_equal(temp,f['T_interface_bottom_to_top_K']), 'different native profiles')
    need(vap.shape==p.shape and np.all(vap>=0) and np.all(vap<1-XC),'invalid source water VMR')
    with netcdf_file(q89/file,'r',mmap=False) as flux:
        need(np.array_equal(ncvar(flux,'Press',b'Pa'),p), 'source flux pressure differs')
        ref={}
        for gas in ('dry','moist'):
            u=ncvar(flux,gas+'_RadUwFluxLW',b'W m-2')
            d=ncvar(flux,gas+'_RadDwFluxLW',b'W m-2')
            need(len(u)==len(d)==len(p) and d[-1]==0. and np.all(u>=0) and np.all(d>=0),'source LW boundaries')
            ref[gas]={'OLR_W_m2':float(u[-1]),'down_surface_W_m2':float(d[0]),'up_surface_W_m2':float(u[0]), 'down_top_W_m2':float(d[-1])}
    return p,temp,vap,ref

def wet_line(k, t, spec, pr, Nw):
    # Table units cm² per water molecule; whole-mixture pressure and layer T.
    T,P=pr['T'],pr['P']; lp=np.log10(P/1.e5)
    need(T.min()>=k['T'][0] and T.max()<=k['T'][-1], 'unsupported k temperature')
    ti,tx=t.indices(k['T'],T)
    pi,px=t.indices(k['log10P'],np.clip(lp,k['log10P'][0],k['log10P'][-1]))
    z=k['log10k'];px=px[None,:,None];tx=tx[None,:,None]
    y=(1-tx)*((1-px)*z[:,ti,pi,:]+px*z[:,ti,pi+1,:])+tx*((1-px)*z[:,ti+1,pi,:]+px*z[:,ti+1,pi+1,:])
    return np.power(10.,y[spec['parent']].transpose(1,0,2))*Nw[:,None,None]

def continuum_term(tab,T,w,Nw,number_density,t):
    # Table log10 cm5/molecule^2 vs log lambda and temperature; explicit finite support.
    need(T.min()>=tab['T'][0] and T.max()<=tab['T'][-1], 'unsupported continuum temperature')
    valid=(w>=tab['wavelengths'][0])&(w<=tab['wavelengths'][-1])
    wi,wx=t.indices(np.log(tab['wavelengths']),np.log(w[valid]))
    ti,tx=t.indices(tab['T'],T)
    z=tab['log10xs'];v0=(1-wx)[None,:]*z[wi[None,:],ti[:,None]]+wx[None,:]*z[wi[None,:]+1,ti[:,None]]
    v1=(1-wx)[None,:]*z[wi[None,:],ti[:,None]+1]+wx[None,:]*z[wi[None,:]+1,ti[:,None]+1]
    sigma=np.zeros((len(T),len(w)))
    sigma[:,valid]=10.**((1-tx)[:,None]*v0+tx[:,None]*v1)
    tau=sigma*Nw[:,None]*number_density[:,None]
    need(np.all(tau>=0) and np.isfinite(tau).all(), 'nonphysical continuum optical depth')
    return tau,valid

def mixture(pr,q,t):
    xn=1-XC-q
    need(np.all(q>=0) and np.all(xn>=0) and np.max(np.abs(XC+q+xn-1.))<1e-14,'mole fractions')
    M=XC*MC+xn*MN+q*MW
    ncol=pr['dp']/t.G/M*t.NA/1.e4
    Nw=ncol*q
    work=dict(pr, N=ncol*XC, density=XC*pr['P']/(t.KB*pr['T'])/1.e6)
    columns=[float((ncol*vm*1.e4/t.NA*m).sum()) for vm,m in [(XC,MC),(xn,MN),(q,MW)]]
    check_mass=abs(sum(columns)-pr['dp'].sum()/t.G)
    need(check_mass < 1e-8, 'hydrostatic gas mass mismatch')
    return work,Nw,{'whole_gas_pressure_column_kg_m2':float(pr['dp'].sum()/t.G),'species_columns_kg_m2':dict(zip(['CO2','N2','H2O'],columns)),
        'max_mass_identity_residual_kg_m2':float(check_mass),'min_max_mixture_kg_per_mol':[float(M.min()),float(M.max())],
        'max_H2O_centered_VMR':float(q.max()),'cold_pressure_mass_fraction':float(pr['dp'][pr['T']<200].sum()/pr['dp'].sum()),
        'cold_H2O_column_fraction':(float(Nw[pr['T']<200].sum()/Nw.sum()) if Nw.sum() else None)}

def aggregate(t, lc, lw, ci, coldscale, F, S, rank, mode):
    # Chunk only the wavelength axis. Every rank pair is preserved across ALL layers.
    need(lc.shape==lw.shape and ci.shape==lc.shape[:2] and len(rank)==8,'spectral arrays')
    if mode=='random': w=(rank[:,None]*rank[None,:]).reshape(-1)
    else: w=rank
    need(abs(w.sum()-1.)<2e-15, 'combined rank normalization')
    total={}
    for i in range(0,len(S),64):
        sl=slice(i,i+64); ca=(ci[:,sl]*coldscale[:,None])[:,:,None]
        if mode=='random':
            combined=(lc[:,sl,:,None]+lw[:,sl,None,:]).reshape(lc.shape[0],len(S[sl]),64)
        elif mode=='comonotonic': combined=lc[:,sl,:]+lw[:,sl,:]
        elif mode=='no_water_lines': combined=lc[:,sl,:]
        else: raise ValueError(mode)
        tau=combined+ca
        rr=t.radiance_boundary(tau,F[:,sl],S[sl],w)
        for k,v in rr.items(): total[k]=total.get(k,0.)+v
    need(abs(total['boundary_flux_identity_residual_W_m2'])<1e-7,'radiative boundary identity')
    need(abs(total['OLR_W_m2']-(total['up_surface_W_m2']-total['down_surface_W_m2'])-total['net_divergence_W_m2'])<1e-7,'sum of LW flux divergences')
    return total

def minus(a,b):
    return {f:float(a[f]-b[f]) for f in FLUX}

def within(a):
    return all(abs(a[f])<=5. for f in FLUX)

def evaluate(f,p,vap,ref,gr,old,t,k,c,water,continua,sp,rank):
    # Exactly Q338 nested native grid. Never move a source boundary.
    cross=t.pressure_grid(f,256)['crossing']
    e=np.unique(np.r_[p,cross])[::-1]
    sub=np.unique(np.r_[e,np.sqrt(e[:-1]*e[1:])])[::-1]
    pr=gr.on_edges(f,sub,cross,t)
    need(np.all(np.isin(p,sub)) and len(sub)==2*len(e)-1,'native×2 edges')
    q=np.interp(np.log(pr['P']),np.log(p[::-1]),vap[::-1])
    F=t.planck_bins(sp['edges'],pr['T']);S=t.planck_bins(sp['edges'],[f['surface_K']])[0]
    groups={};stocks={};partial_meta={}
    for gas,Q in (('dry',np.zeros_like(q)),('moist',q)):
        layer,Nw,stocks[gas]=mixture(pr,Q,t)
        lc,ci,cold,pclamp,outspec=t.optical_depths(k,c,layer,sp)
        lw=wet_line(water,t,sp,pr,Nw)
        modes={}
        for m in MODES:
            scale=np.where(cold,t.MODES[m],1.)
            types=(('no_water_lines',) if gas=='dry' else (('random','comonotonic','no_water_lines') if m=='clamp_200K' else ('random',)))
            r={}
            for typ in types:
                rr=aggregate(t,lc,lw,ci,scale,F,S,rank,typ)
                rr['signed_reference_error_W_m2']=minus(rr,ref[gas])
                rr['both_absolute_reference_within5']=within(rr['signed_reference_error_W_m2'])
                if gas=='dry':
                    prior=old['native_split']['modes'][m]
                    diff=minus(rr,prior)
                    need(max(abs(z) for z in diff.values())<1.e-7,'dry Q338 regression')
                    rr['minus_Q338_dry_W_m2']=diff
                r[typ]=rr
            if gas=='moist' and m=='clamp_200K':
                # Optional physics-only sensitivity: a proper column for each partner, not total air.
                ntot=pr['P']/(t.KB*pr['T'])/1e6
                selfterm,valid=continuum_term(continua[0],pr['T'],sp['mid'],Nw,ntot*Q,t)
                n2term,valid2=continuum_term(continua[1],pr['T'],sp['mid'],Nw,ntot*(1-XC-Q),t)
                need(np.array_equal(valid,valid2) and np.all(scale==1.), 'partial control not central')
                rr=aggregate(t,lc,lw,ci+selfterm+n2term,scale,F,S,rank,'random')
                rr['signed_reference_error_W_m2']=minus(rr,ref[gas])
                rr['both_absolute_reference_within5']=within(rr['signed_reference_error_W_m2'])
                r['random_partial_continuum']=rr
                partial_meta=dict(missing_spectral_cells=int((~valid).sum()),black_flux_outside_table_wavelengths_W_m2=float(S[~valid].sum()),
                    max_column_H2O_self_tau=float(selfterm.sum(axis=0).max()),max_column_actual_H2O_N2_tau=float(n2term.sum(axis=0).max()),
                    partial_minus_lines_only_W_m2=minus(rr,r['random']),includes_H2O_CO2=False)
            modes[m]=r
        groups[gas]=modes
    de=minus(ref['moist'],ref['dry'])
    paired={}
    for m in MODES:
        baseline=groups['dry'][m]['no_water_lines'];wet=groups['moist'][m]
        paired[m]={}
        for typ,result in wet.items():
            val=minus(result,baseline); err=minus(val,de)
            paired[m][typ]={'moist_minus_dry_W_m2':val,'shift_minus_source_shift_W_m2':err,
                  'both_paired_errors_within5':within(err),'both_wet_errors_within5':result['both_absolute_reference_within5'],
                  'both_dry_errors_within5':baseline['both_absolute_reference_within5'],
                  'all_numerical_screen_pass':within(err) and result['both_absolute_reference_within5'] and baseline['both_absolute_reference_within5']}
    z=groups['moist']['clamp_200K']
    return {'profile':f['profile'],'surface_Pa':float(p[0]),'top_Pa':float(p[-1]),'native_interfaces':len(p),'resulting_layers':len(q),'source_H2O_VMR_min_max':[float(vap.min()),float(vap.max())],
            'line_pressure_clamped_layers':int(pclamp.sum()),'line_pressure_clamped_mass_fraction':float(pr['dp'][pclamp].sum()/pr['dp'].sum()),
            'reference':ref,'reference_moist_minus_dry_W_m2':de,'column_diagnostics':stocks,'cases':groups,'paired':paired,
            'random_minus_comonotonic_W_m2':minus(z['random'],z['comonotonic']),
            'water_lines_on_minus_off_at_identical_moist_stock_W_m2':minus(z['random'],z['no_water_lines']),
            'partial_continuum':partial_meta,'conditional_absorption_only':True,'humidity_domain_physically_validated':False,'live_change_permitted':False}

def controls(t,rank):
    need(np.all(rank>0) and abs(rank.sum()-1)<2e-15,'positive normalized ranks')
    # Identical added tau at every passively carried rank must give the same answer.
    rng=np.random.default_rng(339)
    tau1=rng.uniform(size=(3,2,8));tau2=rng.uniform(size=(3,2,8))
    test=np.zeros_like(tau1);ci=np.zeros(tau1.shape[:2]);F=np.array([[4.,7.],[3.,5.],[2.,4.]])
    S=np.array([5.,8.]);scale=np.ones(3)
    r=aggregate(t,tau1,test,ci,scale,F,S,rank,'random')
    co=aggregate(t,tau1,test,ci,scale,F,S,rank,'comonotonic')
    wo=aggregate(t,test,tau2,ci,scale,F,S,rank,'random')
    e=t.radiance_boundary(tau2,F,S,rank)
    err=max(map(abs,[*minus(r,co).values(),*minus(wo,e).values()]))
    need(err < 1.e-12,'random overlap single absorber reduction')
    # One homogeneous layer per-ray transmission is the PRODUCT of rank means.
    x1=np.linspace(0,2,8);x2=np.linspace(.1,5,8);mu=.37
    tr=(np.outer(rank,rank)*np.exp(-(x1[:,None]+x2[None,:])/mu)).sum()
    fact=(np.exp(-x1/mu)@rank)*(np.exp(-x2/mu)@rank)
    need(abs(tr-fact)<1e-14,'independent rank mixing weight product')
    return {'single_gas_reduction_max_error_W_m2':err,'random_overlap_factorization_abs_error':float(abs(tr-fact)),
            'inherited_ray_and_Planck_controls':t.controls()}

def run(q89,q336,q337,q338,optical,water_input):
    checked(HERE/'PROTOCOL.md','protocol');checked(HERE/'SUPPLEMENT.md')
    f=json.loads(checked(q336/'fixture.json'))
    for src in ('hdf.py','transfer.py'): checked(q337/src)
    checked(q338/'run.py','Q338/run.py')
    old={x['profile']:x for x in json.loads(checked(q338/'results.json','Q338/results.json'))['cases']}
    sys.path.insert(0,str(q337.resolve()))
    import hdf, transfer as t
    need(Path(hdf.__file__).resolve()==(q337/'hdf.py').resolve() and Path(t.__file__).resolve()==(q337/'transfer.py').resolve(),'wrong Q337 module')
    gs=importlib.util.spec_from_file_location('q338_grid',q338/'run.py');gr=importlib.util.module_from_spec(gs);gs.loader.exec_module(gr)
    k,c=hdf.load(optical)
    for waterfile in ('H2O-k.h5','H2O-H2O-CIA.h5','H2O-N2-CIA.h5'): checked(water_input/waterfile)
    # Register independent v0.3.4 pin with Q337's hash-validating reader, then restore.
    hdf.PINS['H2O-k.h5']=PINS['H2O-k.h5']
    try: water=hdf.read(water_input/'H2O-k.h5',['wavelengths','T','log10P','weights','log10k'])
    finally: del hdf.PINS['H2O-k.h5']
    continua=[]
    for fn in ('H2O-H2O-CIA.h5','H2O-N2-CIA.h5'):
        hdf.PINS[fn]=PINS[fn]
        try: tab=hdf.read(water_input/fn,['wavelengths','T','log10xs'])
        finally: del hdf.PINS[fn]
        need(tab['log10xs'].shape==(len(tab['wavelengths']),len(tab['T'])) and all(np.isfinite(v).all() for v in tab.values()), 'continuum axes')
        need(np.all(np.diff(tab['T'])>0) and np.all(np.diff(tab['wavelengths'])>0),'continuum not monotone axes')
        continua.append(tab)
    for key in ('wavelengths','T','log10P','weights'):
        need(np.array_equal(k[key],water[key]),'mixed k axes differ: '+key)
    need(water['log10k'].shape==k['log10k'].shape and np.isfinite(water['log10k']).all(),'invalid H2O table')
    rank=k['weights']/k['weights'].sum()
    ctl=controls(t,rank)
    sp=t.spectral_grid(k,c);need(len(sp['parent'])==607,'changed optical integration')
    profiles=[]
    for src in f['profiles']:
        key=src['profile'];file={'6hPa':'modern-dry-moist.nc','500hPa':'500hPa-dry-moist.nc'}[key]
        p,temp,vap,ref=source_data(q89,key,file,src)
        profiles.append(evaluate(src,p,vap,ref,gr,old[key],t,k,c,water,continua,sp,rank))
    s_wide=float(t.planck_bins(sp['edges'],[250.])[0].sum())
    s_ref=float(t.planck_bins(np.array([1.e4/2222.,1.e4/10.]),[250.],64)[0,0])
    return {'block':'Q339','base_commit':BASE,'sha256_inputs':{**PINS,**hdf.PINS},
            'Q89_data_DOI':'10.34474/data.jmsj.21118705','comparison_to_independent_LBL_not_measurement':True,
            'species_masses_kg_mol':{'CO2':MC,'N2':MN,'H2O':MW},'xCO2':XC,'g_m_s2':t.G,
            'wavelength_cells':len(sp['mid']),'dry_ranks':8,'wet_random_pairs':64,'wet_comonotonic_ranks':8,
            'ground_250K_ideal_black_flux_in_our_band_W_m2':s_wide,'ground_250K_ideal_black_flux_in_reference_LW_band_W_m2':s_ref,
            'controls':ctl,'profiles':profiles,'physical_domain_pass':False,
            'decision':'Conditional two-gas fixed-state LW diagnostic. Air-broadened water lines without matched continuum are not a CO2-broadened source model. No validation of cold CO2 CIA, weather, or 144/193/223 mbar. Do not change IX.'}

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for key,num in [('q89',89),('q336',336),('q337',337),('q338',338)]:
        a.add_argument('--'+key,type=Path,default=HERE.parent/f'Q-{num}')
    a.add_argument('--optical',required=True,type=Path,help='raw tagged CO2-k.h5 and CO2-CO2-CIA.h5; not redistributed')
    a.add_argument('--water-input',required=True,type=Path,help='H2O-k.h5, H2O-H2O-CIA.h5 and H2O-N2-CIA.h5 tagged inputs, not redistributed')
    print(json.dumps(run(**vars(a.parse_args())),ensure_ascii=False,indent=2,allow_nan=False))
