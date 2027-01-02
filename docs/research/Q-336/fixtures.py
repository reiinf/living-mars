"""Extract and pin exact Takahashi et al. CC BY4.0 Q89 source-interface profiles."""
from pathlib import Path
import hashlib,json,argparse
from scipy.io import netcdf_file
import numpy as np
PINS={'profile.nc':'d2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f',
      'modern-dry-moist.nc':'901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a',
      '500hPa-dry-moist.nc':'640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d'}
G=3.72
SPECIES={'CO2':.953,'N2':.047}
def require(ok,msg):
    if not ok:raise AssertionError(msg)
def verify_file(p):
    require(hashlib.sha256(p.read_bytes()).hexdigest()==PINS[p.name],'source hash mismatch: '+str(p))
def field(f,key,units):
    v=f.variables[key]
    require(v.units==units,'units changed: '+key)
    x=v.data.astype(float).copy()
    require(x.ndim==1 and np.isfinite(x).all(),'invalid data: '+key)
    return x
def log_profile_integral(p,t):
    hi,lo=p[:-1],p[1:];th,tl=t[:-1],t[1:]
    lr=np.log(hi/lo);sl=(th-tl)/lr
    return float(np.sum(tl*(hi-lo)+sl*(hi*lr-hi+lo))/(p[0]-p[-1]))
def grid(p,t,n):
    edge=np.geomspace(p[0],p[-1],n+1)
    cen=np.sqrt(edge[:-1]*edge[1:])
    te=np.interp(np.log(cen),np.log(p[::-1]),t[::-1])
    w=edge[:-1]-edge[1:]
    return dict(n_layers=n,bottom_layer_delta_Pa=float(w[0]),bottom_center_K=float(te[0]),
        top_center_Pa=float(cen[-1]),column_mass_kg_m2=float(w.sum()/G),
        midpoint_logP_interpolated_massmean_K=float(w@te/w.sum()))
def run(q89):
    for k in PINS:verify_file(q89/k)
    rows=[]
    with netcdf_file(q89/'profile.nc','r',mmap=False) as ff:
      for label,name in [('6hPa','modern-dry-moist.nc'),('500hPa','500hPa-dry-moist.nc')]:
        p=field(ff,'Press.'+label,b'Pa');t=field(ff,'temp.'+label,b'K')
        require(len(p)==len(t) and np.all(p[:-1]>p[1:]) and p[-1]>0 and np.min(t)>0,'bad source grid')
        with netcdf_file(q89/name,'r',mmap=False) as fl:
            require(np.array_equal(p,field(fl,'Press',b'Pa')),'flux pressure differs from temperature profile')
            u=field(fl,'dry_RadUwFluxLW',b'W m-2');d=field(fl,'dry_RadDwFluxLW',b'W m-2')
        require(len(u)==len(d)==len(p),'LW array length')
        require(d[-1]==0. and (u>=0).all() and (d>=0).all(),'invalid thermal boundary data')
        below=0.
        for a,b,ta,tb in zip(p[:-1],p[1:],t[:-1],t[1:]):
            if ta<200 and tb<200:below+=a-b
            elif (ta<200)!=(tb<200):
                cut=np.exp(np.log(a)+(200-ta)/(tb-ta)*np.log(b/a))
                below+=(a-cut if ta<200 else cut-b)
        rows.append(dict(profile=label,pressure_unit='Pa',temperature_unit='K',LW_flux_unit='W m-2',
            physical_surface_Pa=float(p[0]),physical_top_Pa=float(p[-1]),surface_K=float(t[0]),top_K=float(t[-1]),
            interfaces=len(p),source_layer_count=len(p)-1,
            exact_source_massmean_T_logP_interpolant_K=log_profile_integral(p,t),
            source_pressure_column_mass_fixed_g_kg_m2=float((p[0]-p[-1])/G),
            source_gravity_m_s2=G,vmr_dry=SPECIES,ground_LW_emissivity=1.,
            source_dry_OLR_W_m2=float(u[-1]),source_dry_down_surface_W_m2=float(d[0]),
            source_dry_up_surface_W_m2=float(u[0]),source_dry_down_top_W_m2=float(d[-1]),
            source_below_0p1Pa_mass_fraction=float(max(0.,min(p[0],.1)-p[-1])/(p[0]-p[-1])),
            source_below_200K_CIA_mass_fraction=float(below/(p[0]-p[-1])),
            unmodelled_surface_top_pressure_fraction=float(p[-1]/p[0]),
            predeclared_log_pressure_grid_screen=[grid(p,t,n) for n in (128,256)],
            P_bottom_to_top_Pa=p.tolist(),T_interface_bottom_to_top_K=t.tolist(),
            dry_up_LW_bottom_to_top_W_m2=u.tolist(),dry_down_LW_bottom_to_top_W_m2=d.tolist()))
    return dict(block='Q336',source_note='Takahashi et al. 2023 DOI 10.2151/jmsj.2023-003; CC BY 4.0 original data DOI 10.34474/data.jmsj.21118705; exact fields extracted without fitting or interpolation',
        source_files=PINS,profiles=rows,only_cross_model_reference=True)
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--q89',type=Path,default=Path(__file__).resolve().parents[1]/'Q-89');q=a.parse_args()
    print(json.dumps(run(q.q89),indent=2,ensure_ascii=False,allow_nan=False))
