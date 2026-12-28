"""Extract only published solar optical constants; source pinned in README.
Uses system libnetcdf through ctypes (NetCDF/HDF5; no pip dependencies).
"""
from pathlib import Path
import ctypes as C,csv,hashlib,sys
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'inputs/rfidx_ice_v2.nc'
if hashlib.sha256(p.read_bytes()).hexdigest()!='a6a45dfb169a5c7c7ebab3ec6dbb3659d866ac4a60e8c9056488c92fbdf7059f':raise ValueError('wrong source')
lib=C.CDLL('libnetcdf.so.22');i=C.c_int();assert lib.nc_open(str(p).encode(),0,C.byref(i))==0
cols=[]
for k in ['wvl','re_co2ice','im_co2ice','re_Wrn08','im_Wrn08']:
 v=C.c_int();assert lib.nc_inq_varid(i,k.encode(),C.byref(v))==0
 a=(C.c_double*480)();assert lib.nc_get_var_double(i,v,a)==0;cols.append(list(a))
lib.nc_close(i)
w=csv.writer(sys.stdout,lineterminator='\n');w.writerows(zip(*cols))
