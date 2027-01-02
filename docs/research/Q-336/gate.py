"""Q336 dry fixed-profile guard. Default audit uses no candidate runtime.
Optional exact-profile diagnostic requires an official installed and version-pinned runtime;
the optical support gate cannot pass for these two profiles with v0.3.4 data.
"""
import argparse,hashlib,importlib.util,json,math,tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
BASE='e48aba833c8256078eceb17ee875bbea6a50295b'
FIX='41a6884b9823f485ed8d7b088b66f950c6e7c7d0e94a10dbaddcf374129138fa'
PROTOCOL='90111b7110c36f82cf02f0c836de60e0c264a203c3954494aa345a49dc1f64cc'
STELLAR='758169155516883c44dbe818721b5ce9b194e3112cd3f2c89e65cc90149ea655'
EXPECTED_VERSIONS={'photochem':'0.9.3','photochem_clima_data':'0.3.4'}
# Actual HDF5 axes separately verified from official v0.3.4 files (see SOURCE-NOTE).
DATA={'CO2.h5':'3af1ca7d40eb3a89842c9cf012fb2b80ba1dfab3616f1c9673ccee6408391a6d',
      'CO2-CO2.h5':'0cde97a34609831c1c30a903aeef57094372f3c31b251acb85511cf5f46c7ad6',
      'N2-N2.h5':'b01e160fb65f28786bcedb5c88d2e31a860c249552f36924b88638e1968d0889'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def audit():
    assert sha(HERE/'PROTOCOL.md')==PROTOCOL
    assert sha(HERE/'fixture.json')==FIX
    fixture=json.loads((HERE/'fixture.json').read_text())
    rows=[]
    for f in fixture['profiles']:
        P=f['P_bottom_to_top_Pa'];T=f['T_interface_bottom_to_top_K']
        assert len(P)==len(T)==f['interfaces'] and all(a>b>0 for a,b in zip(P,P[1:]))
        assert f['vmr_dry']=={'CO2':.953,'N2':.047}
        assert f['source_dry_down_top_W_m2']==0.
        assert f['source_dry_OLR_W_m2']==f['dry_up_LW_bottom_to_top_W_m2'][-1]
        assert f['source_dry_down_surface_W_m2']==f['dry_down_LW_bottom_to_top_W_m2'][0]
        bad=[]
        if min(P)<.1 or max(P)>1.e8:bad.append('CO2 k pressure table 0.1..1e8 Pa')
        if min(T)<50 or max(T)>2000:bad.append('CO2 k temperature table 50..2000 K')
        if min(T)<200 or max(T)>700:bad.append('CO2-CO2 CIA temperature table 200..700 K')
        if min(T)<60 or max(T)>360:bad.append('N2-N2 CIA temperature table 60..360 K')
        rows.append(dict(profile=f['profile'],surface_Pa=P[0],top_Pa=P[-1],min_temperature_K=min(T),max_temperature_K=max(T),
            unsupported_axes=bad,full_table_support=not bad,
            mass_fraction_below_CO2_k_pressure=f['source_below_0p1Pa_mass_fraction'],
            mass_fraction_below_CO2_CIA_temperature=f['source_below_200K_CIA_mass_fraction'],
            reference_OLR_W_m2=f['source_dry_OLR_W_m2'],reference_down_LW_W_m2=f['source_dry_down_surface_W_m2'],
            score=None))
    return dict(block='Q336',base_commit=BASE,fixture_sha256=FIX,protocol_sha256=PROTOCOL,expected_package_versions=EXPECTED_VERSIONS,
        optical_data_support=rows,scoring_threshold_absolute_W_m2=5,grid_refinement_threshold_absolute_W_m2=1,
        supported_complete_gate_pass=False,dense_144_193_223_tests_authorized=False,
        note='Optical support refusal is not an OLR prediction, validation, or error estimate. No profile altered.')
def verify_installed_runtime(env_prefix):
    # Conda's own package metadata establishes the exact installed builds.
    import os
    from sys import prefix
    actual=Path(prefix).resolve()
    assert actual==env_prefix.resolve(),'run with Python in the declared conda environment'
    records={}
    for p in (actual/'conda-meta').glob('*.json'):
        m=json.loads(p.read_text());n=m.get('name')
        if n in EXPECTED_VERSIONS:
            assert m.get('version')==EXPECTED_VERSIONS[n],f'unsupported vendor version {n}'
            records[n]={k:m.get(k) for k in ('name','version','build','subdir','channel','url','sha256')}
    assert set(records)==set(EXPECTED_VERSIONS),'incomplete vendor package installation'
    return records
def check_data(data_dir):
    # Require exact inspected HDF bytes; check only the declared vendor data tree.
    pins={}
    for name,digest in DATA.items():
        matches=[p for p in data_dir.rglob(name) if p.is_file()]
        assert len(matches)==1,f'missing or ambiguous vendor data file {name}'
        p=matches[0]
        assert sha(p)==digest,f'vendor base data hash mismatch: {name}'
        pins[name]={'relative_path':str(p.relative_to(data_dir)),'sha256':digest}
    return pins
def diagnostic(args,report):
    """Fixed-profile diagnostic ONLY, never launches additional pressure cases.
    Raises safely if official constructor/settings/axis interfaces differ.
    """
    import numpy as np
    records=verify_installed_runtime(args.env)
    pins=check_data(args.data)
    assert args.stellar_sha256==STELLAR and sha(args.stellar)==STELLAR,'stellar fixture hash mismatch'
    from photochem.utils import settings_file_for_climate,species_file_for_climate
    from photochem.clima import AdiabatClimate
    fixture=json.loads((HERE/'fixture.json').read_text())
    # Match the source constant surface gravity, use specified Mars radius for
    # vendor hydrostatic variation. This is a declared model difference, not fit.
    R=3.3962e8;G_cgs=6.67430e-8;g_cgs=372.
    M=g_cgs*R**2/G_cgs
    scores=[]
    for f in fixture['profiles']:
      rr={}
      for nz in (128,256):
        with tempfile.TemporaryDirectory(prefix='q336-clima-') as name:
            folder=Path(name);sf=str(folder/'species.yaml');cf=str(folder/'settings.yaml')
            species_file_for_climate(filename=sf,species=['CO2','N2'],condensates=[])
            settings_file_for_climate(filename=cf,planet_mass=M,planet_radius=R,
                number_of_layers=nz,number_of_zenith_angles=4,surface_albedo=.2,
                opacities={'k-distributions':True,'CIA':True,'rayleigh':True,'photolysis-xs':True})
            c=AdiabatClimate(species_file=sf,settings_file=cf,flux_file=str(args.stellar),
                data_dir=str(args.data),double_radiative_grid=False)
            names=[str(s) for s in c.species_names]
            assert set(names)=={'CO2','N2'},f'wrong species set {names}'
            c.P_top=10*f['physical_top_Pa']
            assert math.isclose(c.P_top,10*f['physical_top_Pa'],rel_tol=1.e-12)
            c.rad.surface_emissivity=np.ones_like(c.rad.surface_emissivity)
            assert np.all(c.rad.surface_emissivity==1)
            assert c.rad.has_hard_surface
            P=np.array(f['P_bottom_to_top_Pa'])*10.;T=np.array(f['T_interface_bottom_to_top_K'])
            mix=np.tile([f['vmr_dry'][v] for v in names],(len(P),1))
            ISR,OLR=c.TOA_fluxes_dry(P,T,mix)
            u=np.array(c.rad.wrk_ir.fup_n,dtype=float)/1000.;d=np.array(c.rad.wrk_ir.fdn_n,dtype=float)/1000.
            assert len(u)==len(d) and len(u)>1 and np.isfinite(u).all() and np.isfinite(d).all()
            assert abs(float(OLR)/1000-u[-1])<=1.e-6 and abs(d[-1])<=1.e-6
            assert abs(u[0]-5.670374419e-8*T[0]**4)<1.
            rr[str(nz)]=dict(profile=f['profile'],nz_setting=nz,thermal_interfaces=len(u),OLR_W_m2=float(u[-1]),
                down_surface_W_m2=float(d[0]),up_surface_W_m2=float(u[0]),down_top_W_m2=float(d[-1]),
                abs_OLR_error_W_m2=abs(float(u[-1])-f['source_dry_OLR_W_m2']),
                abs_down_error_W_m2=abs(float(d[0])-f['source_dry_down_surface_W_m2']),
                ISR_not_scored_W_m2=float(ISR)/1000.,species_order=names,
                physical_input_P_surface_Pa=float(P[0]/10),physical_input_P_top_Pa=float(P[-1]/10),
                input_T_min_K=float(T.min()),input_T_max_K=float(T.max()),
                settings_yaml_sha256=sha(Path(cf)),species_yaml_sha256=sha(Path(sf)))
      a,b=rr['128'],rr['256']
      scores.append(dict(profile=f['profile'],runs=rr,diagnostic_both_flux_refinement_W_m2={
          'OLR':abs(a['OLR_W_m2']-b['OLR_W_m2']),'down':abs(a['down_surface_W_m2']-b['down_surface_W_m2'])},
          diagnostic_numeric_only=True,full_supported_pass=False))
    report['runtime_diagnostic']={'package_metadata':records,'optical_data_pins':pins,'runs':scores,
        'gravity_geometry':{'surface_cm_s2':g_cgs,'radius_cm':R,'mass_g':M,'vendor_variable_gravity':True},
        'stellar_fixture_sha256':args.stellar_sha256,'warning':'outside declared CIA support; no scores establish validation'}
    return report
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--diagnostic',action='store_true',help='optional unsupported-profile diagnostic; requires installed vendor environment and pinned official data')
    p.add_argument('--env',type=Path);p.add_argument('--data',type=Path);p.add_argument('--stellar',type=Path);p.add_argument('--stellar-sha256')
    args=p.parse_args();d=audit()
    if args.diagnostic:
        if not (args.env and args.data and args.stellar):p.error('explicit vendor environment, data, and stellar fixture required')
        try: d=diagnostic(args,d)
        except Exception as e:
            d['runtime_diagnostic']={'executed_full_comparison':False,'exception_type':type(e).__name__,'message':str(e)}
    else: d['runtime_diagnostic']={'executed_full_comparison':False,'reason':'default physical-source support audit only'}
    print(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=False))
