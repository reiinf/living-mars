"""Lossless bounded field codec. Little-endian integer deltas / float XOR,
byte shuffle, zlib. Each column independently CRC-protected. No quantization."""
import struct,zlib
import numpy as np
MAGIC=b'Q256L1\0\0';HEAD=struct.Struct('<8sH');COL=struct.Struct('<BBIII')
DTYPES={1:np.dtype('<u2'),2:np.dtype('<u4'),3:np.dtype('<f8')}
MAX_ROWS=100000;MAX_FIELDS=16;MAX_BYTES=4000000
def _shuffle(a):
    return np.ascontiguousarray(a).view(np.uint8).reshape(len(a),a.dtype.itemsize).T.copy().tobytes()
def _unshuffle(b,dtype,n):
    return np.frombuffer(b,dtype=np.uint8).reshape(dtype.itemsize,n).T.copy().reshape(-1).view(dtype)
def _transform(a,code):
    if code==3:
        u=a.view('<u8');v=u.copy();v[1:]=u[1:]^u[:-1];return v
    v=a.copy();v[1:]=a[1:]-a[:-1];return v
def _restore(v,code):
    if code==3:return np.bitwise_xor.accumulate(v).view('<f8')
    return np.cumsum(v,dtype=v.dtype)
def encode(columns):
    if len(columns)>MAX_FIELDS:raise ValueError("field cap")
    parts=[HEAD.pack(MAGIC,len(columns))];raw=0
    for a in columns:
        a=np.asarray(a);code=next((k for k,d in DTYPES.items()if a.dtype==d),None)
        if code is None or a.ndim!=1 or len(a)>MAX_ROWS:raise ValueError("dtype or row cap")
        raw+=a.nbytes
        if raw>MAX_BYTES:raise ValueError("byte cap")
        a=np.ascontiguousarray(a);q0=zlib.compress(_shuffle(a),6);q1=zlib.compress(_shuffle(_transform(a,code)),6)
        mode=0 if len(q0)<=len(q1) else 1;payload=q0 if mode==0 else q1
        parts.append(COL.pack(code,mode,len(a),len(payload),zlib.crc32(a.tobytes())));parts.append(payload)
    return b''.join(parts)
def decode(blob):
    if len(blob)>MAX_BYTES+1024:raise ValueError("encoded size cap")
    if len(blob)<HEAD.size:raise ValueError("truncated header")
    magic,ncol=HEAD.unpack_from(blob)
    if magic!=MAGIC or ncol>MAX_FIELDS:raise ValueError("invalid header")
    pos=HEAD.size;raw=0;out=[]
    for _ in range(ncol):
        if pos+COL.size>len(blob):raise ValueError("truncated column")
        code,mode,n,size,crc=COL.unpack_from(blob,pos);pos+=COL.size
        if code not in DTYPES or mode not in (0,1)or n>MAX_ROWS or pos+size>len(blob):raise ValueError("invalid column")
        d=DTYPES[code];expected=n*d.itemsize;raw+=expected
        if raw>MAX_BYTES:raise ValueError("decoded byte cap")
        de=zlib.decompressobj()
        a=de.decompress(blob[pos:pos+size],expected+1);pos+=size
        if len(a)!=expected or not de.eof or de.unused_data or de.unconsumed_tail:raise ValueError("invalid compressed extent")
        dtype=np.dtype('<u8')if code==3 and mode else d
        v=_unshuffle(a,dtype,n)
        if mode:v=_restore(v,code)
        if zlib.crc32(v.tobytes())!=crc:raise ValueError("column crc mismatch")
        out.append(v)
    if pos!=len(blob):raise ValueError("trailing data")
    return out
