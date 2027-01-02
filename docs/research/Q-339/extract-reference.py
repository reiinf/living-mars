"""Extract exact Q89 moist VMRs and reference boundary fluxes, without model fitting.
Usage: python extract-reference.py path/to/Q-89 > moist-reference.json
CC BY 4.0 dataset: Takahashi et al. (2022), doi:10.34474/data.jmsj.21118705.
The supplementary conditional water column uses log-P interpolation and ideal-mixture hydrostatics.
"""
from pathlib import Path
import hashlib, json, sys
import numpy as np
from scipy.io import netcdf_file
from scipy.integrate import quad
PIN={'profile.nc':'d2adfadb24ae527a4719904a5b658d3f75b97be083c567ce6afe08fff51a271f','modern-dry-moist.nc':'901ef9b142ae9f563504536aa938cac299c5ac4879dcf3024cbc63d76ea9532a','500hPa-dry-moist.nc':'640eb16d44d2fcc2c88254e1cd07bcc6dcab12150543f9f3aa7cfc928a93f56d'}

def read(f, key, units, name=None):
    v=f.variables[key]
    if v.units!=units or (name and v.long_name!=name): raise ValueError(f'wrong metadata {key}')
    data=v.data.astype(float).copy()
    if data.ndim!=1 or not np.isfinite(data).all(): raise ValueError(f'invalid {key}')
    return data

def water_mass(p,w,p_limit=None):
    """kg/m² at pressures below p_limit, no unrepresented p < source top."""
    vals=[]
    for ph,pl,wh,wl in zip(p,p[1:],w,w[1:]):
        hi=ph if p_limit is None else min(p_limit,ph)
        if hi<=pl: continue
        def f(P):
            x=wl+(wh-wl)*np.log(P/pl)/np.log(ph/pl)
            return x*.01801528/(.953*.0440095+(.047-x)*.0280134+x*.01801528)/3.72
        vals.append(quad(f,pl,hi,epsabs=1e-14)[0])
    return float(sum(vals))

def build(d):
    for name,pin in PIN.items():
        if hashlib.sha256((d/name).read_bytes()).hexdigest()!=pin: raise ValueError('source changed: '+name)
    models={}
    for label,file in [('6hPa','modern-dry-moist.nc'),('500hPa','500hPa-dry-moist.nc')]:
        with netcdf_file(d/'profile.nc','r',mmap=False) as f:
            p=read(f,'Press.'+label,b'Pa'); t=read(f,'temp.'+label,b'K'); w=read(f,'h2o.'+label,b'1',b'H2O volume mixing ratio')
        if not (p.size==t.size==w.size and all(np.diff(p)<0) and all((w>=0)&(w<.047))): raise ValueError('bad source coordinates')
        fl={};
        with netcdf_file(d/file,'r',mmap=False) as f:
            if not np.array_equal(read(f,'Press',b'Pa'),p): raise ValueError('different pressure grid')
            for v in ['dry','moist']:
                u=read(f,v+'_RadUwFluxLW',b'W m-2'); b=read(f,v+'_RadDwFluxLW',b'W m-2')
                if u.shape!=p.shape or b.shape!=p.shape or b[-1]!=0 or min(b)<0: raise ValueError('bad flux grid')
                fl[v]={'OLR':float(u[-1]),'down_surface':float(b[0])}
        fl['wet_minus_dry']={k:fl['moist'][k]-fl['dry'][k] for k in fl['moist']}
        crossing=np.where((t[:-1]>=200)&(t[1:]<200))[0]
        if crossing.size!=1: raise ValueError('unexpected cold-domain topology')
        i=crossing[0]; pc=p[i]*(p[i+1]/p[i])**((200-t[i])/(t[i+1]-t[i])); m=water_mass(p,w); cold=water_mass(p,w,pc)
        models[label]={'interfaces_bottom_to_top':len(p),'source_P_Pa':p.tolist(),'source_T_K':t.tolist(),'source_H2O_VMR':w.tolist(),'boundary_flux_W_m2':fl,'derived_hydrostatic_column':{'g_m_s2':3.72,'kg_per_mol':{'H2O':.01801528,'CO2':.0440095,'N2':.0280134},'p_threshold_T200_Pa':float(pc),'water_kg_m2':m,'cold_water_kg_m2':cold,'cold_water_fraction':cold/m,'dry_water_kg_m2':0.}}
    return {'source':'Takahashi et al., doi:10.34474/data.jmsj.21118705, CC BY 4.0. Extracted interface profiles and two boundary fluxes; hydrostatic inventories derived, not source measurements.','input_sha256':PIN,'composition':'xCO2=0.953, xH2O=original volume fraction for wet or 0 for dry, xN2=1-xCO2-xH2O; inert N2 balance.','profiles':models}
if __name__=='__main__':print(json.dumps(build(Path(sys.argv[1])),indent=2,allow_nan=False))
