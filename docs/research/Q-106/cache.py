"""Call actual Q100/Q86/Q80 operators; exact bounded result memoization.
No substitution of geometry or thermodynamic law. Scoped to one serial run.
"""
from collections import OrderedDict
from contextlib import contextmanager
from pathlib import Path
import math
import struct
import sys
import numpy as np
Q100=Path(__file__).resolve().parents[1]/'Q-100/adaptive'
sys.path.insert(0,str(Q100))
import run as qrun
m=qrun.m
ORIGINAL_THERMAL=m.q.q80.phase
ORIGINAL_AIR=m.q.phase
# The model passes IEEE-754 binary64 inputs; never silently normalize
# other types, signed zeroes, NaNs, or unsupported access values.
KINDS={float:0,np.float64:1}
def key(values,access=None):
    if access is not None and type(access) is not bool:return None
    mask=0
    for i,x in enumerate(values):
        t=KINDS.get(type(x))
        if t is None or not math.isfinite(x):return None
        mask|=t<<i
    return (mask,access,struct.pack('<'+'d'*len(values),*values))

class Memo:
    def __init__(self,capacity=8192):
        if type(capacity) is not int or capacity<0 or capacity>65536:raise ValueError('capacity')
        self.capacity=capacity;self.tables=[OrderedDict(),OrderedDict()]
        self.count=[dict(calls=0,hits=0,misses=0,bypasses=0,evictions=0,peak=0)for _ in range(2)]
    def _invoke(self,which,args,cachekey,fn):
        c=self.count[which];c['calls']+=1
        table=self.tables[which]
        if cachekey is None or not self.capacity:
            c['bypasses']+=1
            return fn(*args)
        if cachekey in table:
            c['hits']+=1
            return table[cachekey]
        c['misses']+=1
        result=fn(*args) # exceptions are never cached
        if len(table)==self.capacity:
            table.popitem(last=False);c['evictions']+=1
        table[cachekey]=result
        c['peak']=max(c['peak'],len(table))
        return result
    def thermal(self,W,E,C,A,g=m.G):
        args=(W,E,C,A,g)
        return self._invoke(0,args,key(args),ORIGINAL_THERMAL)
    def air(self,W,E,C,A,Vg,Md,oldv,access,g=m.G):
        args=(W,E,C,A,Vg,Md,oldv,access,g)
        k=key(args[:7]+args[8:],access) if type(access) is bool else None
        return self._invoke(1,args,k,ORIGINAL_AIR)
    def stats(self):
        return dict(capacity_per_operator=self.capacity,thermal=dict(self.count[0]),air=dict(self.count[1]))
@contextmanager
def exact_memo(capacity=8192):
    if m.q.phase is not ORIGINAL_AIR or m.q.q80.phase is not ORIGINAL_THERMAL:
        raise RuntimeError('nested/concurrent substitution forbidden')
    memo=Memo(capacity)
    m.q.phase=memo.air;m.q.q80.phase=memo.thermal
    try:yield memo
    finally:
        m.q.phase=ORIGINAL_AIR;m.q.q80.phase=ORIGINAL_THERMAL
