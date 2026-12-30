"""Finite-volume diagnostics on actual Q46 condensed phase states, research only."""
from pathlib import Path
import math,sys,importlib.util
from dataclasses import replace
BASE=Path(__file__).resolve().parents[2]
def load(name,path):
 s=importlib.util.spec_from_file_location(name,BASE/path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m
phase=load('q48_salt_geometry','Q-46/cold-salt/model.py')
hyd=load('q48_hyd_geo','Q-42/hydraulic/model.py')
RI,RW,RS=917.,1000.,2160.
RH=1610.
def volumes(p,rho_hh=RH):
    """Q46 Phases or dict with its keys. All masses kg, volumes m³.
    Liquid additive approximation inherited from Q42 (not measured dense brine)."""
    if not math.isfinite(rho_hh) or not 1590<=rho_hh<=1654:raise ValueError('unsupported hydrate density sensitivity')
    a=vars(p) if not isinstance(p,dict) else p
    keys=('liquid_water','dissolved_salt','ice','hh_water','hh_salt','halite')
    if any(not math.isfinite(a[k]) or a[k]<0 for k in keys):raise ValueError('negative/nonfinite phase')
    vL=a['liquid_water']/RW+a['dissolved_salt']/RS
    vI=a['ice']/RI;vH=(a['hh_salt']+a['hh_water'])/rho_hh;vS=a['halite']/RS
    return dict(liquid=vL,ice=vI,hydrate=vH,halite=vS,solid=vI+vH+vS,condensed=vL+vI+vH+vS,
                unhydrated_constituent_volume=vI+vS+a['hh_water']/RI+a['hh_salt']/RS+vL,
                hydration_delta=vH-a['hh_water']/RI-a['hh_salt']/RS)
def void(p,V,rho_hh=RH,reserve=.02):
    if not math.isfinite(V) or V<=0 or not 0<reserve<1:raise ValueError('pore/reserve')
    a=volumes(p,rho_hh);v=V-a['condensed']
    if v<reserve*V:raise ValueError('condensed stock exceeds pore reserve')
    return v
def area(p,V,closure='distributed',vulnerable=1.,rho_hh=RH):
    """Conditional solid occupancy -> open area; not actual saturation or wet connectivity.
    'ice-only' reproduces old Q42 aperture, 'distributed' counts all immobile solids,
    'neck' assigns all solid to a declared vulnerable subvolume, 'detached' none to conduit.
    All closures have identical total condensed/gas volumes."""
    if not math.isfinite(vulnerable) or not 0<vulnerable<=1:raise ValueError('vulnerable fractional volume')
    v=volumes(p,rho_hh)
    void(p,V,rho_hh)
    if closure=='detached':return 1.
    if closure=='ice-only':f=v['ice']/(V*vulnerable)
    elif closure=='distributed':f=v['solid']/V
    elif closure=='neck':f=v['solid']/(V*vulnerable)
    else:raise ValueError('closure')
    return max(0.,1-f)
def gate(p,V,closure='distributed',vulnerable=1.,rho_hh=RH,connected=True):
    """Conductance ratio G/G0; availability of mobile water separate from area.
    Connected is an externally stated assumption, never inferred from volume."""
    a=area(p,V,closure,vulnerable,rho_hh)
    d=volumes(p,rho_hh)
    return dict(area=a,aperture2=a*a,available=d['liquid']>0 and connected,
                effective_G_ratio=a*a if d['liquid']>0 and connected else 0.)
def q42_ratio(p,V,closure='ice-only',vulnerable=.1,rho_hh=RH):
    """Actual Q42 conductance interface: equivalent ice volume solely as geometry argument.
    No pretending hydrate is ice thermodynamically, no Q42 phase/EOS reinterpretation."""
    a=volumes(p,rho_hh)
    if closure=='ice-only':solid=a['ice']
    elif closure=='neck':solid=a['solid']
    else:raise ValueError('Q42 comparison closure')
    from types import SimpleNamespace
    n=[SimpleNamespace(V=V),SimpleNamespace(V=V)]
    t=hyd.Tube(0,1,.0004,.1,.0027,vulnerable=vulnerable)
    base=hyd.conductance(t,n,[{'ice':0.},{'ice':0.}])
    return hyd.conductance(t,n,[{'ice':solid*RI},{'ice':0.}])/base
def finite_heat_plan(b,V,targets,rho_hh=RH,cap=1e6):
    """Finite heat-actuator phase/volume diagnostics with fixed dry ideal-gas stock
    at the same temperature. Actual Q46 E inversion uses substrate C + N Cv;
    gas U relative 0C included exactly, condensed E is Q46 enthalpy approximation.
    No phase-boundary pressure correction, no flow, vent work or vapor chemistry.
    The rigid volume has no exterior mechanical work. Diagnostic pressure is not
    added again as energy; no claim of separate phase-level mechanical equilibrium."""
    if not math.isfinite(cap) or cap<=0:raise ValueError('bank capacity')
    start=b.point(targets[0]);vg0=void(start,V,rho_hh)
    n=10000*vg0/(hyd.R*(start['t']+273.15));Cv=29.
    coupled=replace(b,C=b.C+n*Cv)
    prev=coupled.point(targets[0])['E'];bank=cap/2;total=prev+bank;rows=[]
    for target in targets:
        p=coupled.point(target); q=p['E']-prev
        bank-=q
        if not 0<=bank<=cap:raise ValueError('heat bank exhausted')
        s=coupled.solve(p['E'])
        if abs(s['t']-target)>1e-10:raise AssertionError('E inverse')
        vg=void(s,V,rho_hh);v=volumes(s,rho_hh)
        apertures={k:gate(s,V,k,vulnerable=.1,rho_hh=rho_hh) for k in ('ice-only','distributed','neck','detached')}
        rows.append(dict(t=target,state=s,heat=q,bank=bank,energy_residual=s['E']+bank-total,volume=v,gas_void=vg,
                         gas_mol=n,gas_energy_relative_J=n*Cv*s['t'],same_gas_p=n*hyd.R*(s['t']+273.15)/vg,geometry=apertures))
        prev=p['E']
    return rows
