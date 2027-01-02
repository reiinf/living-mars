"""Lossless byte-shuffled two-axis modular delta coding of exact binary64
trajectory. No quantization. Store raw SHA for independent decode check."""
import hashlib,numpy as np
def encode_temperature(T):
 a=np.ascontiguousarray(T,dtype='<f8');u=a.view('<u8');r,c=u.shape
 d=np.diff(u,axis=0,prepend=np.zeros((1,c),dtype='<u8'));d=np.diff(d,axis=1,prepend=np.zeros((r,1),dtype='<u8'));v=np.ascontiguousarray(d,dtype='<u8').view(np.uint8).reshape(-1,8).T.copy()
 return dict(Tpacked=v,Tshape=np.array(a.shape,dtype=np.int64),rawTSHA=np.array(hashlib.sha256(a.tobytes()).hexdigest()))
def decode_temperature(z):
 shape=tuple(z['Tshape']);raw=np.ascontiguousarray(z['Tpacked'].T).view('<u8').reshape(shape);a=np.cumsum(raw,axis=1,dtype=np.uint64);a=np.cumsum(a,axis=0,dtype=np.uint64);T=np.asarray(a,dtype='<u8').view('<f8');assert hashlib.sha256(T.tobytes()).hexdigest()==str(z['rawTSHA']);return T
