"""Exact local-scoped Q114 speedup; retarget checked Q118 definitions, plus exact scalar surface memo.
Physical state, coefficients, roots, tolerance, update ordering and all original guards unchanged.
"""
from pathlib import Path
import sys,hashlib,inspect,dataclasses
from contextlib import contextmanager
from collections import OrderedDict
import numpy as np
P=Path(__file__).resolve().parent;D=P.parent
EXPECTED={'Q-118/accelerated.py':'62b02987f2675018831ed3ccab229303531a6045e1560767322df45906925176','Q-114/model.py':'172b022cb84cfe18e483901132cea8d962010c85f55e5159af8fa3eb5f3af9e8','Q-114/experiment.py':'383ff3e3536753f8271f76cc40e800d4f4de41b4d8d641617c00db8553ca98cd','Q-108/model.py':'4a853497d0909bdc0c8a1d8318bde668cab00f2ee3da6e714045e0a2562f05c4','Q-49/sphere/thermo.py':'1339cce71fc1dc1ab5f3076e76a270aa20c02df4cbb095e809d94f8372c82a13','Q-45/warm-column/model.py':'11562d6aeadf71928704a0db9026f93a6982312739836007e322c52fa22443ac','Q-45/thermo/thermo.py':'0c8d8341e88f29495e0eb8192380fde03bf5c887a02000276d2164a7cf953c47'}
for f,h in EXPECTED.items():
    if hashlib.sha256((D/f).read_bytes()).hexdigest()!=h:raise RuntimeError('source changed '+f)
sys.path.insert(0,str(D/'Q-114'))
import experiment as x
import model as coupled
m=coupled.q108;ground=coupled.ground
BASE_STEP=m.step;BASE_GEOMETRY=m.geometry;BASE_EQ=m.th.equilibrium;BASE_DECODE=ground.surface_decode
PARAMS=type(m.p);BASE_OFFSET=PARAMS.vapour_offset
# Retarget exact Q118 transformations to Q114's actual q108 and q49 module
# instances, rather than importing another solver instance into Q114's state.
source=(D/'Q-118/accelerated.py').read_text();fragment=source[source.index('def exactly_once('):source.index('@contextmanager')]
exec(compile(fragment,'<Q118 exact source derivation>','exec'),globals())

def typed_bits(v):return (type(v),np.asarray(v,dtype='<f8').tobytes())

def surface_sources():
    s=inspect.getsource(BASE_DECODE)
    s=exactly_once(s,'def surface_decode(', 'def fast_surface_decode(')
    body=s[s.index('  def pt('):s.index('  T.append(t);L.append(l)')]
    # The complete original scalar branch, including thermodynamic root
    # bracketing and branch decisions, executes on all misses. Cache only a
    # result proven by this exact branch. All vector and deep checks stay.
    derived='  key=_q124_surface_key(f,E,p,Cs)\n  cached=_q124_cache.get(key) if key is not None else None\n  if cached is not None:\n   t,l=cached\n   _q124_cache.move_to_end(key)\n   if _q124_probe is not None:_q124_probe["surfaceHits"]+=1\n  else:\n'+''.join(' '+line+'\n' for line in body.splitlines())+'   if key is not None:\n    _q124_cache[key]=(t,l)\n    if len(_q124_cache)>8192:_q124_cache.popitem(last=False)\n   if _q124_probe is not None:_q124_probe["surfaceMisses"]+=1\n'
    return exactly_once(s,body,derived)

@contextmanager
def exact_session(p0,*,extended=True,probe=False):
    if m.step is not BASE_STEP or m.geometry is not BASE_GEOMETRY or m.th.equilibrium is not BASE_EQ or PARAMS.vapour_offset is not BASE_OFFSET or ground.surface_decode is not BASE_DECODE:raise RuntimeError('nested/concurrent scope unsupported')
    if type(p0) is not PARAMS or p0!=dataclasses.replace(m.p,href=p0.href):raise ValueError('unsupported parameter set')
    pkey=key_parameters(p0);mkey=key_parameters(m.p);val=BASE_OFFSET.__get__(p0,PARAMS)
    offkeys=('Rv','tref','ice_ref_h','cpv');offsetkey=tuple(typed_bits(getattr(p0,k)) for k in offkeys)
    # Known exact scalar signatures, direct equality is equivalent to bits
    # for bounded positive immutable fields, except signed zero. All four
    # default offset operands are strictly positive in this scope.
    offvals=tuple(getattr(p0,k) for k in offkeys)
    if not all(float(v)>0 for v in offvals):raise ValueError('positive fixed offset inputs required')
    svals=offvals+(p0.href,);stypes=tuple(type(v) for v in svals);hrefkey=typed_bits(p0.href)
    stats=dict(dryCalls=0,newtonCompletedVectors=0,offsetHits=0,offsetFallback=0,surfaceHits=0,surfaceMisses=0,surfaceEntries=0)
    cache=OrderedDict()
    def accepted(pp):return pp is p0 and key_parameters(pp)==pkey and key_parameters(m.p)==mkey
    def offset_ok(pp):
        if type(pp) is not PARAMS:return False
        return all(type(getattr(pp,k)) is type(v) and getattr(pp,k)==v for k,v in zip(offkeys,offvals))
    def offset(pp):
        # Q118 identity guard if not extended. Q124 permits effective g
        # scalar adapters used by Q114 ground exchange, but only identical
        # four actual vapour_offset operands; g not used in that property.
        ok=offset_ok(pp) if extended else pp is p0 and tuple(typed_bits(getattr(pp,k)) for k in offkeys)==offsetkey
        if ok:
            if probe:stats['offsetHits']+=1
            return val
        if probe:stats['offsetFallback']+=1
        return BASE_OFFSET.__get__(pp,PARAMS)
    def surface_key(f,E,pp,Cs):
        # Surface enthalpy/phase root uses only these immutable caloric
        # fields, f/E, Cs; g, dry cp/R, rotation, and grid geometry unused.
        # Require same positive inputs, exact href sign/representation and
        # actual Python/numpy scalar types, otherwise no memoization.
        if not offset_ok(pp) or typed_bits(pp.href)!=hrefkey or pp.Tmin!=p0.Tmin or pp.Tmax!=p0.Tmax:return None
        if type(f) is not np.float64 or type(E) is not np.float64 or type(Cs) not in (float,np.float64):return None
        return (f.tobytes(),E.tobytes(),typed_bits(Cs))
    g,s,q=derived_sources();mg=dict(BASE_GEOMETRY.__globals__);mg['_q118_accepted']=accepted
    exec(compile(g,'<Q124 geometry>','exec'),mg);exec(compile(s,'<Q124 step>','exec'),mg);mg['geometry']=mg['fast_geometry']
    tg=dict(BASE_EQ.__globals__);tg['_q118_accepted']=accepted;tg['_q118_probe']=stats if probe else None
    exec(compile(q,'<Q124 equilibrium>','exec'),tg)
    sg=dict(BASE_DECODE.__globals__);sg.update(_q124_cache=cache,_q124_probe=stats if probe else None,_q124_surface_key=surface_key)
    exec(compile(surface_sources(),'<Q124 exact surface scalar memo>','exec'),sg)
    try:
        setattr(PARAMS,'vapour_offset',property(offset));m.th.equilibrium=tg['fast_equilibrium'];m.geometry=mg['fast_geometry'];m.step=mg['fast_step']
        if extended:ground.surface_decode=sg['fast_surface_decode']
        yield stats if probe else None
    finally:
        stats['surfaceEntries']=len(cache);setattr(PARAMS,'vapour_offset',BASE_OFFSET);m.th.equilibrium=BASE_EQ;m.geometry=BASE_GEOMETRY;m.step=BASE_STEP;ground.surface_decode=BASE_DECODE
    if not accepted(p0):raise RuntimeError('parameter changed in scoped execution')
