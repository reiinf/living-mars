"""Solar allocation study, no live planet computation or network."""
from pathlib import Path
import argparse,hashlib,importlib.util,json,sys
import numpy as np
from scipy.io import netcdf_file
import rayleigh,twostream as sw
HERE=Path(__file__).resolve().parent
PINS={
'PROTOCOL.md':'8a6b006d312019057f6735f9b7220459be5d9e57a7aaaa1141359a5b86ec4eed',
'Q336/fixture.json':'41a6884b9823f485ed8d7b088b66f950c6e7c7d0e94a10dbaddcf374129138fa',
'Q337/hdf.py':'05e576574bbe3d924d019bc807af30c3951f53f38f80c065cbf45e4030d3428b',
'Q337/transfer.py':'5613c344b430767b1147a4bab508d38ee463013092d309baf850cb0c3dce4b96',
'Q338/run.py':'98333b95e40e17256f064ba65ce9908b93f806f9c1552367b8b4f5b34d93495c',
'Q339/run.py':'3d04f4a8cb89189b7612e9320d5f0e7cae66f9045ee04d0c0c684c8657294297',
'newguey2003.txt':'7d13a54da72abb285be1a7399991a76fafc41abcf47b1d843f47c62909ff7e59'}
SW_MIN_UM=1e4/41666
SW_MAX_UM=1e4/2222
F0={'6hPa':588.8,'500hPa':441.6}
SOLAR_HEADER_TOTAL=1366.1
M= ('reflected_top_W_m2','absorbed_surface_W_m2','absorbed_air_W_m2')
wet_modes=('rayleigh','no_rayleigh','rayleigh_partial_water')
dry_modes=('rayleigh','no_rayleigh')
def need(x,msg):
    if not x: raise AssertionError(msg)

def checked(path,key=None):
    raw=Path(path).read_bytes()
    need(hashlib.sha256(raw).hexdigest()==PINS[key or Path(path).name], 'pin mismatch: '+str(path))
    return raw

def load_module(name,p):
    gs=importlib.util.spec_from_file_location(name,p);gr=importlib.util.module_from_spec(gs);gs.loader.exec_module(gr)
    return gr

def source_solar(path):
    raw=checked(path,'newguey2003.txt').decode('latin1')
    data=[]
    for row in raw.splitlines():
        p=row.strip().split()
        if len(p)==2:
            try: data.append(tuple(map(float,p)))
            except ValueError: pass
    dat=np.asarray(data)
    need(dat.shape==(2460,2) and np.isfinite(dat).all() and np.all(dat[:,1]>=0) and np.all(np.diff(dat[:,0])>0),'wrong solar array')
    return dat[:,0],dat[:,1]

def solar_bins(spec,solar):
    bounds=spec['edges']*1000;wl,flux=solar
    need(wl[0]<=bounds[0] and wl[-1]>=bounds[-1],'solar outside table')
    # Exact integrals of the declared piecewise linear file, no fitting/interpolation of targets.
    z=np.unique(np.r_[bounds,wl[(wl>bounds[0])&(wl<bounds[-1])]])
    v=np.interp(z,wl,flux);area=np.r_[0.,np.cumsum(np.diff(z)*(v[:-1]+v[1:])/2.)]
    cum=area[np.searchsorted(z,bounds)]
    inc=np.diff(cum)
    need(np.all(inc>0),'nonpositive SW subbin')
    return inc

def spectral_sw(k,c,t):
    s=t.spectral_grid(k,c)
    need(len(s['mid'])==607,'wrong parent spectral grid')
    E=np.r_[SW_MIN_UM,s['edges'][(s['edges']>SW_MIN_UM)&(s['edges']<SW_MAX_UM)],SW_MAX_UM]
    W=np.sqrt(E[:-1]*E[1:]);i=np.searchsorted(k['wavelengths'],W,side='right')-1
    return dict(edges=E,mid=W,parent=i)

def budget(inc,up,net):
    R=float(up[0]);A=float(net[-1]);atm=float(net[0]-net[-1])
    residual=inc-R-A-atm
    need(abs(residual)<1.e-7,'solar energy allocation identity')
    return dict(incident_top_W_m2=float(inc),reflected_top_W_m2=R,absorbed_surface_W_m2=A,absorbed_air_W_m2=atm,planet_absorbed_W_m2=A+atm,closure_W_m2=float(residual))

def dif(a,b):
    return {f:float(a[f]-b[f]) for f in M}

def within(a):
    return max(abs(z) for z in a.values())<=5.

def fixed_source_ref(q89,file,pressure_native,q339):
    # Source arrays bottom-to-top. Reverse to align with transfer.
    out={}
    with netcdf_file(q89/file,'r',mmap=False) as ff:
        P=q339.ncvar(ff,'Press',b'Pa')
        need(np.array_equal(P,pressure_native),'misaligned solar/reference pressures')
        for gas in ('dry','moist'):
            get=lambda field:q339.ncvar(ff,gas+'_'+field,b'W m-2')[::-1]
            d,u,ld,lu=map(get,['RadDwFluxSW','RadUwFluxSW','RadDwFluxLW','RadUwFluxLW'])
            need(np.min([*d,*u,*ld,*lu])>=0 and abs(sw.ALBEDO*d[-1]-u[-1])<1.e-8 and ld[0]==0.,'source boundary')
            net=d-u; bud=budget(d[0],u,net)
            cum=net[0]-net
            net_top=float(net[0]-lu[0]);net_surf=float(net[-1]+ld[-1]-lu[-1])
            combined=dict(net_top_into_planet_W_m2=net_top,net_into_surface_W_m2=net_surf,net_into_air_W_m2=net_top-net_surf)
            out[gas]=dict(budget=bud,cumulative_atmos_absorption_W_m2=cum,combined_SW_LW=combined)
    need(abs(out['dry']['budget']['incident_top_W_m2']-out['moist']['budget']['incident_top_W_m2'])<1.e-7,'wet and dry source top differs')
    return out

def transfer(incoming,rank,lc,lw,cia,ray,gas,case,extra):
    # Optics bottom-to-top; transfer top down. Weight solar power & probabilities only after solving each deterministic ray pair.
    n=len(lc);u=np.zeros(n+1);d=u.copy();direct=u.copy();net=u.copy()
    p=rank if gas=='dry' else (rank[:,None]*rank[None,:]).reshape(-1)
    need(abs(p.sum()-1)<2e-15,'invalid rank product')
    for beg in range(0,len(incoming),12):
        sl=slice(beg,beg+12)
        a=lc[:,sl,:] if gas=='dry' else (lc[:,sl,:,None]+lw[:,sl,None,:]).reshape(n,len(incoming[sl]),64)
        a=a+cia[:,sl,None]
        if case=='rayleigh_partial_water':a=a+extra[:,sl,None]
        r=ray[:,sl,None] if case!='no_rayleigh' else np.zeros((n,len(incoming[sl]),1))
        z=sw.solve(a[::-1],r[::-1])
        w=incoming[sl,None]*p[None,:]
        for target,key in ((u,'U'),(d,'D'),(direct,'B'),(net,'net')):
            target+=(z[key]*w[None,:,:]).sum(axis=(1,2))
    inc=float(incoming.sum())
    need(abs(d[0])<1e-12 and abs(direct[0]-inc)<1e-10,'TOA direct boundary')
    need(abs(u[-1]-sw.ALBEDO*(d[-1]+direct[-1]))<1.e-10,'surface albedo')
    need(np.max(np.abs(net-(direct+d-u)))<1.e-9,'net reconstruction')
    layer=net[:-1]-net[1:]
    need(np.min(layer)>-1e-9,'negative atmospheric absorption')
    bud=budget(inc,u,net)
    need(abs(float(layer.sum())-bud['absorbed_air_W_m2'])<1e-8,'sum layers')
    return bud,net[0]-net,direct[-1],d[-1],float(layer.min())

def vertical(native,full,cum,ref):
    # Native pressure is top-to-bottom, exact nodes (not tolerance based).
    indices=np.searchsorted(full,native)
    need(np.array_equal(full[indices],native),'lost source levels')
    r=cum[indices]-ref
    split=int(np.argmin(abs(native-(native[0]+native[-1])/2)))
    return dict(max_abs_cumulative_residual_W_m2=float(abs(r).max()),
        rms_cumulative_residual_W_m2=float(np.sqrt(np.mean(r*r))),
        pressure_half_split_native_Pa=float(native[split]),
        source_upper_half_absorbed_W_m2=float(ref[split]),
        source_lower_half_absorbed_W_m2=float(ref[-1]-ref[split]),
        model_upper_half_absorbed_W_m2=float(cum[indices[split]]),
        model_lower_half_absorbed_W_m2=float(cum[-1]-cum[indices[split]]),
        model_native_cumulative=cum[indices].tolist())

def run(q89,q336,q337,q338,q339,optical,water_input,solar_path):
    checked(HERE/'PROTOCOL.md')
    for name,p in [('Q337/hdf.py',q337/'hdf.py'),('Q337/transfer.py',q337/'transfer.py'),('Q338/run.py',q338/'run.py'),('Q339/run.py',q339/'run.py')]:checked(p,name)
    f=json.loads(checked(q336/'fixture.json','Q336/fixture.json'))
    sys.path.insert(0,str(q337.resolve()))
    import hdf,transfer as t
    need(Path(hdf.__file__).resolve()==(q337/'hdf.py').resolve() and Path(t.__file__).resolve()==(q337/'transfer.py').resolve(),'wrong inherited modules')
    gr=load_module('q338',q338/'run.py');mw=load_module('q339',q339/'run.py')
    k,c=hdf.load(optical)
    tables={}
    for fn in ('H2O-k.h5','H2O-H2O-CIA.h5','H2O-N2-CIA.h5'):
        path=water_input/fn;mw.checked(path);hdf.PINS[fn]=mw.PINS[fn]
        try: tables[fn]=hdf.read(path,(['wavelengths','T','log10P','weights','log10k'] if fn=='H2O-k.h5' else ['wavelengths','T','log10xs']))
        finally: del hdf.PINS[fn]
    water=tables['H2O-k.h5']
    for ax in ('wavelengths','T','log10P','weights'):need(np.array_equal(k[ax],water[ax]),'mixed k axes differ')
    rank=k['weights']/k['weights'].sum()
    spec=spectral_sw(k,c,t);sun=source_solar(solar_path);ins=solar_bins(spec,sun)
    full_solar=float(np.sum(np.diff(sun[0])*(sun[1][:-1]+sun[1][1:])*0.5))
    sigC,sigAir,sigW=rayleigh.cross_sections(spec['mid'])
    sigma55=rayleigh.cross_sections(np.array([.55]));sigma1=rayleigh.cross_sections(np.array([1.]))
    output=[]
    for fp in f['profiles']:
        key=fp['profile'];file={'6hPa':'modern-dry-moist.nc','500hPa':'500hPa-dry-moist.nc'}[key]
        p,temp,vap,ref_lw=mw.source_data(q89,key,file,fp)
        refs=fixed_source_ref(q89,file,p,mw)
        cross=t.pressure_grid(fp,256)['crossing'];e=np.unique(np.r_[p,cross])[::-1];sub=np.unique(np.r_[e,np.sqrt(e[:-1]*e[1:])])[::-1]
        pr=gr.on_edges(fp,sub,cross,t);q=np.interp(np.log(pr['P']),np.log(p[::-1]),vap[::-1])
        incoming=ins*(F0[key]/SOLAR_HEADER_TOTAL)*sw.MU0
        all_cases={};vrows={};optstats={}
        for gas,Q in (('dry',np.zeros_like(q)),('moist',q)):
            layer,Nw,stock=mw.mixture(pr,Q,t);lc,ci,cold,pclamp,outs=t.optical_depths(k,c,layer,spec)
            lw=mw.wet_line(water,t,spec,pr,Nw)
            # hydrostatic column species, cm^-2. Not mass or actual volume fraction of N2 cross section.
            Nt=layer['N']/mw.XC;Nrest=Nt*(1.-mw.XC-Q)
            ray=layer['N'][:,None]*sigC[None,:]+Nrest[:,None]*sigAir[None,:]+Nw[:,None]*sigW[None,:]
            ntot=pr['P']/(t.KB*pr['T'])/1e6
            selfterm,valid=mw.continuum_term(tables['H2O-H2O-CIA.h5'],pr['T'],spec['mid'],Nw,ntot*Q,t)
            n2term,valid2=mw.continuum_term(tables['H2O-N2-CIA.h5'],pr['T'],spec['mid'],Nw,ntot*(1-mw.XC-Q),t)
            need(np.array_equal(valid,valid2),'continuum spectral mismatch')
            extra=selfterm+n2term
            optstats[gas]=dict(stock=stock,max_rayleigh_column_tau=float(ray.sum(axis=0).max()),
                max_CIA_column_tau=float(ci.sum(axis=0).max()),
                max_partial_water_column_tau=float(extra.sum(axis=0).max()),
                incident_solar_outside_partial_water_wavelength_range_W_m2=float(incoming[~valid].sum()))
            cases={}
            for case in (dry_modes if gas=='dry' else wet_modes):
                bud,cum,beam_surf,diff_surf,min_abs=transfer(incoming,rank,lc,lw,ci,ray,gas,case,extra)
                d=dif(bud,refs[gas]['budget'])
                v=vertical(p[::-1],pr['edges'][::-1],cum,refs[gas]['cumulative_atmos_absorption_W_m2'])
                row=dict(budget=bud,signed_reference_error_W_m2=d,all_three_absolute_errors_within5=within(d),
                    direct_down_surface_W_m2=float(beam_surf),diffuse_down_surface_W_m2=float(diff_surf),
                    minimum_native_split_layer_absorption_W_m2=min_abs,
                    vertical={k:value for k,value in v.items() if k!='model_native_cumulative'})
                if case=='rayleigh':
                    vrows[gas]={'source_native_cumulative_W_m2':refs[gas]['cumulative_atmos_absorption_W_m2'].tolist(),'model_native_cumulative_W_m2':v['model_native_cumulative']}
                cases[case]=row
            all_cases[gas]=cases
        p_ref=dif(refs['moist']['budget'],refs['dry']['budget'])
        paired={}
        for mode in wet_modes:
            wet=all_cases['moist'][mode];dry=all_cases['dry'][mode if mode in dry_modes else 'rayleigh']
            eff=dif(wet['budget'],dry['budget']);err=dif(eff,p_ref)
            paired[mode]=dict(moist_minus_dry_W_m2=eff,paired_error_W_m2=err,all_three_paired_errors_within5=within(err),
                all_absolute_and_paired_within5=within(err) and wet['all_three_absolute_errors_within5'] and dry['all_three_absolute_errors_within5'])
        comb={gas:refs[gas]['combined_SW_LW'] for gas in ('dry','moist')}
        comb['moist_minus_dry']={k:comb['moist'][k]-comb['dry'][k] for k in comb['moist']}
        output.append(dict(profile=key,reference_budget={gas:refs[gas]['budget'] for gas in refs},reference_moist_minus_dry_W_m2=p_ref,
            actual_incident_beam_normal_nominal_W_m2=F0[key],candidate_incident_top_W_m2=float(incoming.sum()),
            model_minus_source_top_incident_W_m2=float(incoming.sum()-refs['dry']['budget']['incident_top_W_m2']),
            split_native_layer_count=len(pr['T']),native_pressure_top_to_bottom_Pa=p[::-1].tolist(),
            reference_combined_SW_LW_into_reservoirs=comb,primary_vertical_native=vrows,modeled=all_cases,paired=paired,optical_support=optstats,
            physical_domain_pass=False,live_change_permitted=False))
    return dict(block='Q340',sha256_inputs={**PINS,**hdf.PINS,**{k:mw.PINS[k] for k in tables}},mu_direct=sw.MU0,mu_diffuse=float(sw.MU),ground_albedo=sw.ALBEDO,
        solar_header_total_W_m2=SOLAR_HEADER_TOTAL,solar_file_full_piecewise_linear_W_m2=full_solar,
        solar_file_SW_interval_um=[SW_MIN_UM,SW_MAX_UM],solar_file_SW_interval_integral_W_m2=float(ins.sum()),
        sw_cells=len(ins),dry_rank_count=8,moist_rank_pair_count=64,rayleigh_species_sigma_cm2_at_550nm=dict(zip(['CO2','inert_air','H2O'],[float(r[0]) for r in sigma55])),
        rayleigh_species_sigma_cm2_at_1um=dict(zip(['CO2','inert_air','H2O'],[float(r[0]) for r in sigma1])),
        solar_transfer_controls=sw.controls(),cases=output,
        decision='Conditional matched-profile solar partitioning and exact original combined fixed-state budget only. Not a warming rate, climate validation or IX transfer.')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for key,num in [('q89',89),('q336',336),('q337',337),('q338',338),('q339',339)]:a.add_argument('--'+key,type=Path,default=HERE.parent/f'Q-{num}')
    for name in ('optical','water-input','solar-path'):a.add_argument('--'+name,required=True,type=Path)
    print(json.dumps(run(**vars(a.parse_args())),ensure_ascii=False,indent=2,allow_nan=False))
