"""Q340 SW source energy allocation from exact Q89 NetCDF; no fitting.
Original CC BY 4.0 dataset: doi:10.34474/data.jmsj.21118705.
Usage: python extract-sw-reference.py Q89_directory > sw-reference.json
"""
from pathlib import Path
import hashlib, json, sys
import numpy as np
from scipy.io import netcdf_file
PIN={'profile.nc':'d2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f','modern-dry-moist.nc':'901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a','500hPa-dry-moist.nc':'640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d'}

def field(f,k,units):
    v=f.variables[k]
    if v.units!=units: raise ValueError(f'wrong unit: {k}')
    a=v.data.astype(float).copy()
    if a.ndim!=1 or not np.isfinite(a).all(): raise ValueError(f'invalid {k}')
    return a

def calc(p,u,d):
    if not (len(p)==len(u)==len(d) and np.all(p>0) and np.all(np.diff(p)<0)): raise ValueError('incompatible grid')
    f=d-u # net downward
    # For p bottom-to-top, net at each upper interface minus net at lower equals loss of solar radiation into material.
    layerabs=f[1:]-f[:-1]
    if min(layerabs)<-1e-8: raise ValueError(f'unexpected negative SW uptake: {min(layerabs)}')
    air=float(f[-1]-f[0]);surface=float(f[0]);reflected=float(u[-1]);incoming=float(d[-1]);north=float(d[-1]-u[-1])
    if abs(incoming-air-surface-reflected)>1e-10 or abs(air-sum(layerabs))>1e-10: raise ValueError('SW ledger residual')
    if abs(u[0]-0.2*d[0])>1e-6: raise ValueError('wrong source surface albedo')
    # Deposit above any cut, sampled via linear pressure interpolation of net SW flux (not extra source measurement).
    # Range uses normalized full surface pressure, rather than equal altitude or total modeled mass.
    q=np.array([.01,.1,.25,.5,.75,.9]); cut=q*p[0]; bands=[float(f[-1]-np.interp(c,p[::-1],f[::-1])) for c in cut]
    # Quantile pressures from sorted exact original interface cumulative atmospheric absorption, approximate inversion.
    dep=f[-1]-f; qq=np.array([.1,.5,.9]); at_quantile=np.interp(qq*air,dep[::-1],p[::-1]);
    return {'TOA_down_incoming_Wm2':incoming,'TOA_up_reflected_Wm2':reflected,'planet_total_absorbed_Wm2':north,'ground_absorbed_Wm2':surface,'atmosphere_absorbed_Wm2':air,'fraction_incoming_reflected':reflected/incoming,'fraction_incoming_ground':surface/incoming,'fraction_incoming_air':air/incoming,'fraction_absorbed_air':air/north,'surface_flux_albedo':float(u[0]/d[0]),'net_Wm2_interfaces_bottom_to_top':f.tolist(),'up_SW_interfaces':u.tolist(),'down_SW_interfaces':d.tolist(),'layer_abs_SW_Wm2_bottom_to_top':layerabs.tolist(),'cumulative_absorbed_above_pressure_fraction':{'normalized_pressure':q.tolist(),'Wm2':bands,'fraction_of_air':[b/air for b in bands]},'deposition_quantile_pressures':{'fraction_deposited_above':[.1,.5,.9],'pressure_Pa':at_quantile.tolist(),'pressure_fraction':(at_quantile/p[0]).tolist()},'negative_layer_count':int(np.sum(layerabs<0))}

def build(root):
    for fname,digest in PIN.items():
        if hashlib.sha256((root/fname).read_bytes()).hexdigest()!=digest:raise ValueError('source changed: '+fname)
    prof={}
    for label,filename,F in [('6hPa','modern-dry-moist.nc',588.8),('500hPa','500hPa-dry-moist.nc',441.6)]:
        with netcdf_file(root/'profile.nc','r',mmap=False) as ff:
            p=field(ff,'Press.'+label,b'Pa');temp=field(ff,'temp.'+label,b'K');h2o=field(ff,'h2o.'+label,b'1')
        rows={}
        with netcdf_file(root/filename,'r',mmap=False) as ff:
            if not np.array_equal(field(ff,'Press',b'Pa'),p): raise ValueError('profile differs from SW grid')
            for v in ['dry','moist']:
                rows[v]=calc(p,field(ff,v+'_RadUwFluxSW',b'W m-2'),field(ff,v+'_RadDwFluxSW',b'W m-2'))
        keys=['TOA_down_incoming_Wm2','TOA_up_reflected_Wm2','planet_total_absorbed_Wm2','ground_absorbed_Wm2','atmosphere_absorbed_Wm2','fraction_absorbed_air']
        rows['wet_minus_dry']={k:rows['moist'][k]-rows['dry'][k] for k in keys}
        prof[label]={'source_p_Pa_bottom_to_top':p.tolist(),'source_T_K':temp.tolist(),'source_water_VMR':h2o.tolist(),'incident_bolometric_beam_normal_Wm2':F,'cos_solar_zenith':.5,'SW_window_wavenumber_cm_1':[2222,41666], 'surface_albedo':.2,'reference':rows}
    return {'source':'Takahashi et al. (2023), doi:10.2151/jmsj.2023-003; CC BY 4.0 data doi:10.34474/data.jmsj.21118705','source_file_sha256':PIN,'scope':'Solar-only total hemispheric down/up fluxes; no thermal emission, downward field includes incident beam plus diffuse; no direct/diffuse arrays in file. Energy deposition quantile interpolation linear in pressure and not an independent LBL run.', 'profiles':prof}

if __name__=='__main__':print(json.dumps(build(Path(sys.argv[1])),indent=2,allow_nan=False))
