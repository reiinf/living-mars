#!/usr/bin/env python3
"""Independent Q336 audit of exact Q89 author NetCDF profiles and numerical flux boundaries."""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np
from scipy.io import netcdf_file
PINS={'profile.nc':'d2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f',
      'modern-dry-moist.nc':'901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a',
      '500hPa-dry-moist.nc':'640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d'}
G=3.72  # Takahashi et al. 2023 Table 4, not standard rounded 3.71
SIGMA=5.670374419e-8
XCO2=.953
MM=(.953*44.0095+.047*28.0134)*1e-3
def raw(q89):
    for name,pin in PINS.items():
        fp=q89/name
        assert hashlib.sha256(fp.read_bytes()).hexdigest()==pin
    refs=json.loads((q89/'benchmark.json').read_text())
    assert refs['sourceFiles']==PINS
    out=[]
    with netcdf_file(q89/'profile.nc','r',mmap=False) as ff:
        for i,(tag,fn,levels) in enumerate((('6hPa','modern-dry-moist.nc',102),('500hPa','500hPa-dry-moist.nc',101))):
            pv,tv=ff.variables['Press.'+tag],ff.variables['temp.'+tag]
            assert pv.units==b'Pa' and tv.units==b'K'
            p=pv.data.astype(float).copy(); T=tv.data.astype(float).copy()
            assert p.shape==T.shape==(levels,) and np.all(np.diff(p)<0) and np.all(p>0)
            assert T[0]==250 and T[-1]==(168 if i==0 else 167)
            with netcdf_file(q89/fn,'r',mmap=False) as rf:
                assert np.array_equal(p,rf.variables['Press'].data.astype(float))
                assert rf.variables['Press'].units==b'Pa'
                data={}
                for name in ('RadDwFluxLW','RadUwFluxLW','RadDwFluxSW','RadUwFluxSW'):
                    v=rf.variables['dry_'+name]; assert v.units==b'W m-2'
                    data[name]=v.data.astype(float).copy()
                assert all(a.shape==p.shape and np.all(np.isfinite(a)) for a in data.values())
            u,d=data['RadUwFluxLW'],data['RadDwFluxLW']
            assert d[-1]==0. and d[0]>0
            r=refs['profiles'][i]['reference']['dry']
            assert max(abs(u[0]-r['upLW']),abs(d[0]-r['downLW']),abs(u[-1]-r['OLR']))<1e-12
            dp=p[:-1]-p[1:]
            slope=(T[:-1]-T[1:])/(np.log(p[:-1])-np.log(p[1:]))
            intercept=T[:-1]-slope*np.log(p[:-1])
            # Integrate declared T linear in log P, exactly against mass dP/g.
            I=intercept*dp+slope*((p[:-1]*np.log(p[:-1])-p[:-1])-(p[1:]*np.log(p[1:])-p[1:]))

            # Independent domain audit for verified vendor CO2–CO2 CIA T_min=200 K.
            # Geometric weight for a constant CIA coefficient, fixed x/g: ∫P/T dP.
            gx,gw=np.polynomial.legendre.leggauss(16)
            below=weighted_below=weighted_total=0.
            crossings=[]
            for a,b,ta,tb in zip(p[:-1],p[1:],T[:-1],T[1:]):
                def geom(hi,lo):
                    loghi,loglo=np.log(hi),np.log(lo)
                    z=(loghi+loglo)/2+gx*(loghi-loglo)/2
                    tt=ta+(tb-ta)*(z-np.log(a))/(np.log(b)-np.log(a))
                    return float(np.dot(gw,np.exp(2*z)/tt)*(loghi-loglo)/2)
                weighted_total+=geom(a,b)
                if ta<200 and tb<200:
                    below+=a-b; weighted_below+=geom(a,b)
                elif (ta<200)!=(tb<200):
                    c=float(np.exp(np.log(a)+(np.log(b)-np.log(a))*(200-ta)/(tb-ta)))
                    crossings.append(c)
                    hi,lo=(a,c) if ta<200 else (c,b)
                    below+=hi-lo; weighted_below+=geom(hi,lo)

            regrid=[]
            for nz in (128,256):
                q=np.exp(np.linspace(np.log(p[0]),np.log(p[-1]),2*nz+1))
                tc=np.interp(np.log(q[1::2]),np.log(p[::-1]),T[::-1])
                dm=(q[0:-1:2]-q[2::2])/G
                assert len(tc)==nz and abs(sum(dm)-(p[0]-p[-1])/G)<1e-7
                regrid.append(dict(nz=nz,bottom_dp_Pa=(q[0]-q[2]),bottom_center_K=tc[0],
                    top_center_Pa=q[-2],pressure_weighted_T_K=np.dot(tc,dm)/sum(dm)))
            out.append(dict(profile=tag,levels=levels,layers=levels-1,P_bottom_Pa=p[0],P_top_Pa=p[-1],
                Ts_K=T[0],T_top_K=T[-1],data_reference_U_surface_W_m2=u[0],
                data_reference_D_surface_W_m2=d[0],data_reference_U_top_W_m2=u[-1],top_down_W_m2=d[-1],
                sigma250K_W_m2=SIGMA*250**4,source_column_mass_kg_m2=(p[0]-p[-1])/G,
                mean_molar_mass_g_mol=MM*1000,
                pressure_weighted_logP_T_K=sum(I)/sum(dp),top_fraction=p[-1]/p[0],source_within_profile_fraction_below_0p1Pa=max(0.,min(.1,p[0])-p[-1])/(p[0]-p[-1]),
                source_first_layer_delta_Pa=dp[0],source_first_layer_delta_T_K=T[0]-T[1],
                CIA_temperature_boundary_K=200.,T_below_CIA_domain_pressure_fraction=below/sum(dp),
                T_below_CIA_domain_geometric_density2_fraction=weighted_below/weighted_total,
                T_crossing_200K_Pa=crossings,logP_regrid=regrid))
    return out

def validate_fixture(q89,fixture,out):
    expected=json.loads(fixture.read_text())
    assert expected['source_files']==PINS and expected['only_cross_model_reference'] is True
    assert len(expected['profiles'])==2
    count=0
    with netcdf_file(q89/'profile.nc','r',mmap=False) as ff:
        for i,(tag,fn) in enumerate((('6hPa','modern-dry-moist.nc'),('500hPa','500hPa-dry-moist.nc'))):
            x=expected['profiles'][i]; y=out[i]
            assert x['profile']==tag and x['interfaces']==y['levels'] and x['source_layer_count']==y['layers']
            assert x['vmr_dry']=={'CO2':.953,'N2':.047}
            assert x['source_gravity_m_s2']==3.72 and x['ground_LW_emissivity']==1.
            assert x['pressure_unit']=='Pa' and x['temperature_unit']=='K' and x['LW_flux_unit']=='W m-2'
            a={'P_bottom_to_top_Pa':ff.variables['Press.'+tag].data,
                'T_interface_bottom_to_top_K':ff.variables['temp.'+tag].data}
            with netcdf_file(q89/fn,'r',mmap=False) as rf:
                a.update(dry_up_LW_bottom_to_top_W_m2=rf.variables['dry_RadUwFluxLW'].data.copy(),
                         dry_down_LW_bottom_to_top_W_m2=rf.variables['dry_RadDwFluxLW'].data.copy())
            for key,vals in a.items():
                assert np.array_equal(np.asarray(x[key]),np.asarray(vals,dtype=float))
                count+=len(vals)
            for k1,k2 in [('physical_surface_Pa','P_bottom_Pa'),('physical_top_Pa','P_top_Pa'),
                ('surface_K','Ts_K'),('top_K','T_top_K'),('source_dry_up_surface_W_m2','data_reference_U_surface_W_m2'),
                ('source_dry_down_surface_W_m2','data_reference_D_surface_W_m2'),('source_dry_OLR_W_m2','data_reference_U_top_W_m2'),
                ('source_dry_down_top_W_m2','top_down_W_m2'),('exact_source_massmean_T_logP_interpolant_K','pressure_weighted_logP_T_K'),
                ('source_pressure_column_mass_fixed_g_kg_m2','source_column_mass_kg_m2'),
                ('source_below_0p1Pa_mass_fraction','source_within_profile_fraction_below_0p1Pa'),
                ('source_below_200K_CIA_mass_fraction','T_below_CIA_domain_pressure_fraction')]:
                assert math.isclose(x[k1],y[k2],rel_tol=1e-12,abs_tol=1e-12),(tag,k1,x[k1],y[k2])
            for k,z in enumerate(x['predeclared_log_pressure_grid_screen']):
                r=y['logP_regrid'][k]
                assert z['n_layers']==r['nz'] and abs(z['column_mass_kg_m2']-y['source_column_mass_kg_m2'])<1e-7
                for a,b in [('bottom_layer_delta_Pa','bottom_dp_Pa'),('bottom_center_K','bottom_center_K'),
                            ('top_center_Pa','top_center_Pa'),('midpoint_logP_interpolated_massmean_K','pressure_weighted_T_K')]:
                    assert math.isclose(z[a],r[b],rel_tol=1e-12,abs_tol=1e-10),(tag,a,z[a],r[b])
    assert count==812
    print(f"PASS: {count} exact raw P/T/up/down LW values, dry composition, physical boundaries, units, log-P regrid and domain mass fractions; no synthetic runtime result.")

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--q89',type=Path,default=Path(__file__).resolve().parents[1]/'Q-89')
    a.add_argument('--fixture',type=Path,default=Path(__file__).resolve().with_name('fixture.json'))
    args=a.parse_args()
    out=raw(args.q89)
    validate_fixture(args.q89,args.fixture,out)
    print(json.dumps(out,indent=2))

