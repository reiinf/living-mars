"""Read only the declared HDF5 axes using the system HDF5 high-level C library.
No vendor redistribution or code; the Python h5py reader is an optional equivalent.
"""
from pathlib import Path
import ctypes as C
from ctypes.util import find_library
import hashlib
import numpy as np
PINS={'CO2-k.h5':'3af1ca7d40eb3a89842c9cf012fb2b80ba1dfab3616f1c9673ccee6408391a6d',
      'CO2-CO2-CIA.h5':'0cde97a34609831c1c30a903aeef57094372f3c31b251acb85511cf5f46c7ad6'}
def require(ok,msg):
    if not ok:raise AssertionError(msg)
def read(path,keys):
    path=Path(path)
    require(hashlib.sha256(path.read_bytes()).hexdigest()==PINS[path.name],'vendor input hash mismatch')
    try:
        import h5py
    except ImportError:
        pass
    else:
        with h5py.File(path,'r') as f:return {k:np.asarray(f[k],dtype=np.float64) for k in keys}
    l,h=find_library('hdf5_serial'),find_library('hdf5_serial_hl')
    if not l or not h:raise RuntimeError('h5py or Linux libhdf5_serial + libhdf5_serial_hl required')
    low,hl=C.CDLL(l),C.CDLL(h)
    hid=C.c_longlong
    low.H5Fopen.argtypes=[C.c_char_p,C.c_uint,hid];low.H5Fopen.restype=hid
    low.H5Fclose.argtypes=[hid];low.H5Fclose.restype=C.c_int
    hl.H5LTget_dataset_ndims.argtypes=[hid,C.c_char_p,C.POINTER(C.c_int)];hl.H5LTget_dataset_ndims.restype=C.c_int
    hl.H5LTget_dataset_info.argtypes=[hid,C.c_char_p,C.POINTER(C.c_ulonglong),C.POINTER(C.c_int),C.POINTER(C.c_size_t)];hl.H5LTget_dataset_info.restype=C.c_int
    hl.H5LTread_dataset_double.argtypes=[hid,C.c_char_p,C.POINTER(C.c_double)];hl.H5LTread_dataset_double.restype=C.c_int
    fid=low.H5Fopen(str(path).encode(),0,0)
    require(fid>=0,'cannot open exact HDF')
    try:
        out={}
        for key in keys:
            k=key.encode();n=C.c_int()
            require(hl.H5LTget_dataset_ndims(fid,k,C.byref(n))==0,'missing HDF dataset '+key)
            require(1<=n.value<=4,'unexpected dataset rank '+key)
            dims=(C.c_ulonglong*n.value)();cl=C.c_int();sz=C.c_size_t()
            require(hl.H5LTget_dataset_info(fid,k,dims,C.byref(cl),C.byref(sz))==0,'HDF info failure')
            a=np.empty(tuple(dims),np.float64)
            require(hl.H5LTread_dataset_double(fid,k,a.ctypes.data_as(C.POINTER(C.c_double)))==0,'HDF read failure')
            out[key]=a
        return out
    finally:require(low.H5Fclose(fid)==0,'HDF close failure')
def load(root):
    root=Path(root)
    k=read(root/'CO2-k.h5',['T','log10P','wavelengths','weights','log10k'])
    xs=read(root/'CO2-CO2-CIA.h5',['T','wavelengths','log10xs'])
    for d in (k,xs):
        require(all(np.isfinite(v).all() for v in d.values()),'nonfinite optical data')
        for s in ('T','wavelengths'):
            require(np.all(np.diff(d[s])>0),'optical axis not strictly increasing')
    require(np.all(np.diff(k['log10P'])>0),'pressure axes')
    require(k['log10k'].shape==(len(k['wavelengths'])-1,len(k['T']),len(k['log10P']),len(k['weights'])),'k file order')
    require(xs['log10xs'].shape==(len(xs['wavelengths']),len(xs['T'])),'CIA file order')
    require(np.all(k['weights']>0) and abs(k['weights'].sum()-1)<1e-6,'rank weights')
    return k,xs
