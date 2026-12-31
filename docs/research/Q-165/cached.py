"""Exact key memoization of pure Q117 geometry/caloric inverses.
No formula, tolerance, time step, state or physical branch changed.
Per-step cache; read-only arrays, no approximate keys.
"""
from pathlib import Path
import sys,functools,struct,numpy as np
P=Path(__file__).parent.resolve()
sys.path.insert(0,str(P.parent/'Q-159'))
import extend as e
q=e.q;x=e.x;q129=e.q129
def step(A,U,M,h,solar,strict=True,conditional=True,extend=True,cache=True):
 if not cache:return (*e.step(A,U,M,h,solar,strict=strict,conditional=conditional,extend=extend),None)
 g,d,s=q.geom,q.decode,q.soil
 @functools.lru_cache(maxsize=16384)
 def geom(key):
  a=np.frombuffer(key,dtype=np.float64).reshape(2,4);z=g(a)
  # All consumers treat geometry as immutable; prevent accidental mutation.
  for v in z.values():
   if isinstance(v,np.ndarray):v.setflags(write=False)
  return z
 @functools.lru_cache(maxsize=32768)
 def decode(key):return d(*struct.unpack('=ddd',key))
 @functools.lru_cache(maxsize=4096)
 def soil(key):return s(*struct.unpack('=ddd',key))
 def g1(A):
  a=np.asarray(A)
  if a.dtype!=np.float64 or a.shape!=(2,4):return g(A)
  return geom(a.tobytes(order='C')).copy()
 def d1(h,a,b):return decode(struct.pack('=ddd',h,a,b))
 def s1(u,m,c):return soil(struct.pack('=ddd',u,m,c))
 q.geom=g1;q.decode=d1;q.soil=s1
 try:
  result=e.step(A,U,M,h,solar,strict=strict,conditional=conditional,extend=extend)
  stats={n:fun.cache_info()._asdict()for n,fun in [('geom',geom),('decode',decode),('soil',soil)]}
  return (*result,stats)
 finally:q.geom=g;q.decode=d;q.soil=s
