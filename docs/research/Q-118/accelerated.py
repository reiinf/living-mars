"""Scoped exact Q108 acceleration, derived from hashed original functions.
No physical parameters, phase thresholds, donor/conservation checks or flux law changed.
"""
from pathlib import Path
import sys, hashlib, inspect, dataclasses
from contextlib import contextmanager
import numpy as np
HERE=Path(__file__).resolve().parent
Q108=HERE.parent/'Q-108'
EXPECTED={'Q-108/model.py':'4a853497d0909bdc0c8a1d8318bde668cab00f2ee3da6e714045e0a2562f05c4','Q-108/experiment.py':'02b2196c8306d4580892138ee19232a4e7e68005c4cf042f5eed756383e629cc','Q-49/sphere/thermo.py':'1339cce71fc1dc1ab5f3076e76a270aa20c02df4cbb095e809d94f8372c82a13','Q-45/thermo/thermo.py':'0c8d8341e88f29495e0eb8192380fde03bf5c887a02000276d2164a7cf953c47'}
for f,h in EXPECTED.items():
    if hashlib.sha256((HERE.parent/f).read_bytes()).hexdigest()!=h:raise RuntimeError('source changed: '+f)
sys.path.insert(0,str(Q108))
import experiment as x
import model as m
BASE_STEP=m.step;BASE_GEOMETRY=m.geometry;BASE_EQ=m.th.equilibrium
PARAMS=type(m.p);BASE_OFFSET=PARAMS.vapour_offset

def exactly_once(source,old,new):
    if source.count(old)!=1:raise RuntimeError('source derivation mismatch: '+old)
    return source.replace(old,new)

def derived_sources():
    g=inspect.getsource(BASE_GEOMETRY)
    g=exactly_once(g,'def geometry(', 'def fast_geometry(')
    g=exactly_once(g,"    if p0!=replace(p,href=p0.href):raise ValueError('only enthalpy reference may vary')",
                   "    if not _q118_accepted(p0) and p0!=replace(p,href=p0.href):raise ValueError('only enthalpy reference may vary')")
    s=inspect.getsource(BASE_STEP)
    s=exactly_once(s,'def step(', 'def fast_step(')
    # First upper phase projection is duplicated in the immediately following
    # geometry(). Actual Q49 equilibrium ignores incoming V/L for inversion,
    # after checking stock. Conserved q[:,0:6] does not change.
    s=exactly_once(s,'    nxt[:,1],_=th.equilibrium(nxt[:,1],p0)\n','')
    q=inspect.getsource(BASE_EQ)
    q=exactly_once(q,'def equilibrium(', 'def fast_equilibrium(')
    # All dry, bounded finite mass/temperature and same prevalidated p. For
    # W=0, sat_v=min(0,nonnegative or inf)=0, every valid tv is all vapor.
    # Preserve expression, signs, input masses and final validation. Mixed,
    # invalid, high mass or alternate parameters use the entire base path.
    q=exactly_once(q,' vap=np.zeros(len(s),dtype=bool)',
        ''' if _q118_accepted(p) and np.all(w==0) and np.all(s<=1e9) and np.all(np.isfinite(tv)) and np.all((tv>=p.Tmin)&(tv<=p.Tmax)):
  out=np.asarray(q).copy();out[:,6]=w;out[:,7]=L
  masses(out)
  if _q118_probe is not None:_q118_probe['dryCalls']+=1
  return out,tv
 vap=np.zeros(len(s),dtype=bool)''')
    # Once every vector element satisfies *actual existing* threshold, original
    # Newton iterations preserve every tt and both bounds unchanged. The
    # unchanged post-loop check/inversion guard still executes.
    q=exactly_once(q,'    hh,vv=candidate(tt);diff=hh-EE;done=abs(diff)<=tol[ix]\n    lower=np.where',
        '''    hh,vv=candidate(tt);diff=hh-EE;done=abs(diff)<=tol[ix]
    if np.all(done):
     if _q118_probe is not None:_q118_probe['newtonCompletedVectors']+=1
     break
    lower=np.where''')
    return g,s,q

def key_parameters(p):
    # Frozen dataclass, bounded scope; snapshot exact representation of all
    # fields including scalar types. Unknown types fail to accelerate.
    return tuple((type(getattr(p,f.name)),np.asarray(getattr(p,f.name),dtype='<f8').tobytes())for f in dataclasses.fields(p))

@contextmanager
def exact_session(p0,*,probe=False):
    if m.step is not BASE_STEP or m.geometry is not BASE_GEOMETRY or m.th.equilibrium is not BASE_EQ or PARAMS.vapour_offset is not BASE_OFFSET:raise RuntimeError('nested/concurrent scope unsupported')
    if type(p0) is not PARAMS or p0!=dataclasses.replace(m.p,href=p0.href):raise ValueError('unsupported parameter set')
    pkey=key_parameters(p0);mkey=key_parameters(m.p)
    val=BASE_OFFSET.__get__(p0,PARAMS)
    # Four exact inputs to vapour_offset: Rv, tref, ice_ref_h and cpv. No
    # lookup for other Parameters (including actual scalar fallback).
    offkeys=('Rv','tref','ice_ref_h','cpv')
    offsetkey=tuple((type(getattr(p0,k)),np.asarray(getattr(p0,k),dtype='<f8').tobytes())for k in offkeys)
    stats=dict(dryCalls=0,newtonCompletedVectors=0,offsetHits=0,offsetFallback=0)
    def accepted(pp):
        return pp is p0 and key_parameters(pp)==pkey and key_parameters(m.p)==mkey
    def offset(pp):
        if pp is p0 and all(type(getattr(pp,k)) is t and np.asarray(getattr(pp,k),dtype='<f8').tobytes()==v for k,(t,v) in zip(offkeys,offsetkey)):
            if probe:stats['offsetHits']+=1
            return val
        if probe:stats['offsetFallback']+=1
        return BASE_OFFSET.__get__(pp,PARAMS)
    g,s,q=derived_sources()
    # Functions are defined with original module globals plus closure guards,
    # but never write source modules on disk.
    mg=dict(BASE_GEOMETRY.__globals__);mg['_q118_accepted']=accepted
    exec(compile(g,'<Q118 exact geometry>','exec'),mg)
    exec(compile(s,'<Q118 exact step>','exec'),mg)
    mg['geometry']=mg['fast_geometry']
    tg=dict(BASE_EQ.__globals__);tg['_q118_accepted']=accepted;tg['_q118_probe']=stats if probe else None
    exec(compile(q,'<Q118 exact equilibrium>','exec'),tg)
    try:
        setattr(PARAMS,'vapour_offset',property(offset))
        m.th.equilibrium=tg['fast_equilibrium']
        m.geometry=mg['fast_geometry'];m.step=mg['fast_step']
        yield stats if probe else None
    finally:
        m.step=BASE_STEP;m.geometry=BASE_GEOMETRY;m.th.equilibrium=BASE_EQ
        setattr(PARAMS,'vapour_offset',BASE_OFFSET)
    if not accepted(p0):raise RuntimeError('frozen parameter identity mutated during session')
