"""Q332 research-only. SI, immutable, local stocks. No caller in the IX engine."""
from dataclasses import dataclass, replace
from math import fsum, isfinite, sqrt
from typing import ClassVar

TMIN, TM, TMAX = 200., 273.15, 300.
L_F, C_ICE, C_LIQ = 334000., 2100., 4200.
# M (g/mol), T (K), Cp (J/mol/K), from Q331 sources/SOURCES.json;
# no 250 K datum for CO2 or CO. The demonstration runner verifies every node.
JANAF = {
    'co2': (44.0095, ((200.,32.359),(298.15,37.129),(300.,37.221))),
    'n2':  (28.0134, ((200.,29.107),(250.,29.111),(298.15,29.124),(300.,29.125))),
    'ar':  (39.948,  ((200.,20.786),(250.,20.786),(298.15,20.786),(300.,20.786))),
    'o2':  (31.9988, ((200.,29.126),(250.,29.201),(298.15,29.376),(300.,29.385))),
    'co':  (28.0101, ((200.,29.108),(298.15,29.142),(300.,29.142))),
}
SPECIES=tuple(JANAF)
BREAKS=(200.,250.,298.15,300.)

def finite(x, name):
    if isinstance(x,bool) or not isinstance(x,(int,float)) or not isfinite(x):
        raise ValueError(f'{name}: finite real scalar required')
    return x

def positive(x, name):
    if finite(x,name)<=0: raise ValueError(f'{name}: positive value required')
    return x

def nonnegative(x, name):
    if finite(x,name)<0: raise ValueError(f'{name}: negative value')
    return x

def domain(x, lo, hi, name):
    if not lo<=finite(x,name)<=hi: raise ValueError(f'{name}: outside [{lo}, {hi}]')
    return x

def temperature(x): return domain(x,TMIN,TMAX,'material temperature K')

def species_index(s):
    if not isinstance(s,str) or s not in SPECIES: raise ValueError('unsupported gas species')
    return SPECIES.index(s)

# Exact piecewise primitive of the declared interpolant, NOT measured enthalpy at
# every temperature. Data are linked/pinned in Q331. All heat capacities positive.
def _caloric(s,t):
    species_index(s); temperature(t)
    mm,table=JANAF[s]; integ=0.
    for (a,ca),(b,cb) in zip(table,table[1:]):
        if t<=b:
            x=t-a; c=ca+(cb-ca)*(x/(b-a)); factor=1000./mm
            return c*factor,(integ+x*(ca+c)/2)*factor
        integ+=(b-a)*(ca+cb)/2
    raise AssertionError('unreachable')

def h_j_kg(s,t,ref_k=TM): return _caloric(s,t)[1]-_caloric(s,ref_k)[1]

@dataclass(frozen=True,slots=True)
class Gas:
    """Uniform-T dry hydrostatic column. Fixed reference per species across ports."""
    area_m2: float
    masses: tuple        # extensive kg, order SPECIES
    ref_k: float
    energy_j: float      # extensive H, includes hydrostatic U+PE convention

    def __post_init__(self):
        positive(self.area_m2,'gas area m2'); temperature(self.ref_k)
        if not isinstance(self.masses,tuple) or len(self.masses)!=len(SPECIES):
            raise ValueError('wrong dry mass vector')
        for m in self.masses: nonnegative(m,'gas mass kg')
        positive(fsum(self.masses),'gas total kg (vacuum not supported)')
        domain(self.energy_j,*self.bounds_j,'dry-column enthalpy J')

    @classmethod
    def at(cls,area_m2,masses_kg_m2,temp_k,ref_k=TM):
        positive(area_m2,'gas area m2'); temperature(temp_k); temperature(ref_k)
        if not isinstance(masses_kg_m2,dict): raise ValueError('mapping of supported species required')
        for s,m in masses_kg_m2.items():
            species_index(s); nonnegative(m,'areal gas mass kg/m2')
        ms=tuple(masses_kg_m2.get(s,0.)*area_m2 for s in SPECIES)
        return cls(area_m2,ms,ref_k,fsum(m*h_j_kg(s,temp_k,ref_k) for m,s in zip(ms,SPECIES)))

    def h_at(self,t):
        return fsum(m*h_j_kg(s,t,self.ref_k) for m,s in zip(self.masses,SPECIES))
    def c_at(self,t):
        return fsum(m*_caloric(s,t)[0] for m,s in zip(self.masses,SPECIES))
    @property
    def bounds_j(self): return self.h_at(TMIN),self.h_at(TMAX)
    def temp_at(self,e):
        domain(e,*self.bounds_j,'dry-column enthalpy J')
        # Sum of positive linearly interpolated cp: a quadratic primitive on each
        # common interval. Do not invent observations at interpolated breakpoints.
        for a,b in zip(BREAKS,BREAKS[1:]):
            lo,hi=self.h_at(a),self.h_at(b)
            if e<=hi:
                if e==lo: return a
                if e==hi: return b
                c0,c1=self.c_at(a),self.c_at(b); d=e-lo
                return a+2*d/(c0+sqrt(c0*c0+2*((c1-c0)/(b-a))*d))
        raise AssertionError('unreachable')
    @property
    def temp_k(self): return self.temp_at(self.energy_j)
    @property
    def mass_by_species_kg(self): return dict(zip(SPECIES,self.masses))

@dataclass(frozen=True,slots=True)
class Source:
    """One-way heat bank. Zero means no accessible heat above a *declared* cutoff."""
    area_m2: float
    cap_j_k: float
    cutoff_k: float
    energy_j: float
    def __post_init__(self):
        positive(self.area_m2,'source area m2'); positive(self.cap_j_k,'source C J/K')
        positive(self.cutoff_k,'source cutoff K'); nonnegative(self.energy_j,'accessible source J')
        finite(self.cutoff_k+self.energy_j/self.cap_j_k,'source temperature K')
    @classmethod
    def at(cls,area_m2,stock_j_m2,cap_j_m2_k,cutoff_k):
        positive(area_m2,'source area m2'); nonnegative(stock_j_m2,'source stock J/m2')
        positive(cap_j_m2_k,'source C J/m2/K')
        return cls(area_m2,cap_j_m2_k*area_m2,cutoff_k,stock_j_m2*area_m2)
    @property
    def bounds_j(self): return 0.,float('inf') # no operator in this module recharges a source
    def temp_at(self,e):
        nonnegative(e,'accessible source J'); return finite(self.cutoff_k+e/self.cap_j_k,'source temperature K')
    @property
    def temp_k(self): return self.temp_at(self.energy_j)

@dataclass(frozen=True,slots=True)
class Surface:
    """Finite substrate + thermally equilibrated *protected* condensed water sample."""
    area_m2: float
    dry_cap_j_k: float
    water_kg: float
    energy_j: float
    latent_j_per_kg: ClassVar[float]=L_F
    def __post_init__(self):
        positive(self.area_m2,'surface area m2'); positive(self.dry_cap_j_k,'dry C J/K')
        nonnegative(self.water_kg,'condensed water kg')
        domain(self.energy_j,*self.bounds_j,'surface enthalpy J')
    @classmethod
    def at(cls,area_m2,dry_cap_j_m2_k,water_kg_m2,temp_k,liquid_fraction=None):
        positive(area_m2,'surface area m2'); positive(dry_cap_j_m2_k,'dry C J/m2/K')
        nonnegative(water_kg_m2,'condensed water kg/m2'); temperature(temp_k)
        c=area_m2*dry_cap_j_m2_k; m=area_m2*water_kg_m2
        if liquid_fraction is None:
            if m and temp_k==TM: raise ValueError('specify initial liquid fraction on coexistence plateau')
            f=0. if temp_k<=TM or not m else 1.
        else: f=domain(liquid_fraction,0.,1.,'liquid fraction')
        if (not m and f!=0) or (temp_k<TM and f!=0) or (temp_k>TM and m and f!=1):
            raise ValueError('incompatible equilibrium phase at specified T')
        e=(c+m*(C_ICE if temp_k<=TM else C_LIQ))*(temp_k-TM)+m*L_F*f
        return cls(area_m2,c,m,e)
    @property
    def bounds_j(self):
        return ((self.dry_cap_j_k+self.water_kg*C_ICE)*(TMIN-TM),
                self.water_kg*L_F+(self.dry_cap_j_k+self.water_kg*C_LIQ)*(TMAX-TM))
    def phase_at(self,e):
        domain(e,*self.bounds_j,'surface enthalpy J')
        lf=self.water_kg*L_F
        if e<0: return TM+e/(self.dry_cap_j_k+self.water_kg*C_ICE),0.
        if e>lf: return TM+(e-lf)/(self.dry_cap_j_k+self.water_kg*C_LIQ),self.water_kg
        return TM,e/L_F
    def temp_at(self,e): return self.phase_at(e)[0]
    @property
    def temp_k(self): return self.temp_at(self.energy_j)
    @property
    def liquid_kg(self): return self.phase_at(self.energy_j)[1]
    @property
    def ice_kg(self): return self.water_kg-self.liquid_kg

def _footprint(area_m2, *nodes):
    positive(area_m2,'contact footprint m2')
    if not all(isinstance(n,(Source,Gas,Surface)) for n in nodes): raise ValueError('unsupported node type')
    if area_m2>min(n.area_m2 for n in nodes): raise ValueError('footprint exceeds declared area')
    return area_m2

def contact(a,b,*,conductance_w_m2_k,area_m2,dt_s):
    """Return (new_a,new_b,signed J a→b); implicit end-T flux or explicit source floor."""
    if a is b or (isinstance(a,Source) and isinstance(b,Source)): raise ValueError('invalid contact pair')
    _footprint(area_m2,a,b); nonnegative(conductance_w_m2_k,'conductance W/m2/K'); nonnegative(dt_s,'dt s')
    k=finite(area_m2*conductance_w_m2_k*dt_s,'integrated conductance J/K')
    ta,tb=a.temp_k,b.temp_k; forward=ta>=tb
    hot,cold=(a,b) if forward else (b,a)
    if ta==tb or not k or isinstance(cold,Source): return a,b,0.
    hmin=hot.bounds_j[0]; cmax=cold.bounds_j[1]
    da=hot.energy_j-hmin; db=cmax-cold.energy_j; last=min(da,db)
    if isinstance(hot,Source) and da==0: return a,b,0.
    def endpoints(q):
        # At a representable endpoint use its declared energy instead of subtracting
        # nearly cancelling numbers. This is not an actuator clipping a flux.
        return (hmin if q==da else hot.energy_j-q, cmax if q==db else cold.energy_j+q)
    def residual(q):
        e1,e2=endpoints(q)
        return q-k*(hot.temp_at(e1)-cold.temp_at(e2))
    rlast=residual(last)
    if rlast<0:
        if not (isinstance(hot,Source) and da<=db): raise ValueError('contact exits supported material range')
        q=last
    elif rlast==0: q=last
    else:
        lo,hi=0.,last
        for _ in range(80):
            q=lo+(hi-lo)*.5
            if q==lo or q==hi: break
            if residual(q)>0: hi=q
            else: lo=q
        q=lo+(hi-lo)*.5
    e1,e2=endpoints(q); nh,nc=replace(hot,energy_j=e1),replace(cold,energy_j=e2)
    return (nh,nc,q) if forward else (nc,nh,-q)

def boundary(x,*,flux_w_m2,area_m2,dt_s):
    """Signed externally imposed heat flux, positive into x, not an RTE calculation."""
    if not isinstance(x,(Gas,Surface)): raise ValueError('external heat port accepts gas/surface only')
    _footprint(area_m2,x); finite(flux_w_m2,'signed boundary W/m2'); nonnegative(dt_s,'dt s')
    q=finite(flux_w_m2*area_m2*dt_s,'boundary J')
    return replace(x,energy_j=x.energy_j+q),q

def gas_port(g,species,delta_kg,*,inlet_k=None):
    """External mass port at z=0. Signed kg into gas; also return signed advected J."""
    if not isinstance(g,Gas): raise ValueError('gas port requires dry column')
    ix=species_index(species); finite(delta_kg,'signed kg into gas')
    if delta_kg>0:
        if inlet_k is None: raise ValueError('inlet temperature required')
        t=temperature(inlet_k)
    else:
        if inlet_k is not None: raise ValueError('outlet selects its own stream T; do not specify inlet')
        if delta_kg==0: return g,0.
        if -delta_kg>g.masses[ix]: raise ValueError('overdraw of tagged gas')
        t=g.temp_k
    ms=list(g.masses); ms[ix]+=delta_kg
    q=finite(delta_kg*h_j_kg(species,t,g.ref_k),'advected J')
    # Removing a tagged ideal species at this same temperature is exactly
    # isothermal, even if only a tiny mass is left. For this identity (and for
    # same-T inflow) evaluate the remaining extensive H from the remaining
    # masses, not by subtracting nearly equal large numbers. In particular a
    # legal exactly-200/300 K state stays on the table endpoint; no clipping or
    # extrapolation of an inconsistent state. The signed port energy remains q.
    if delta_kg<0 or t==g.temp_k:
        enew=fsum(m*h_j_kg(s,t,g.ref_k) for m,s in zip(ms,SPECIES))
    else: enew=fsum((g.energy_j,q))
    return replace(g,masses=tuple(ms),energy_j=enew),q

def gas_transfer(donor,receiver,species,mass_kg):
    """Internal, same-level, common-reference selective dry-species port; all or none."""
    if not isinstance(donor,Gas) or not isinstance(receiver,Gas) or donor is receiver:
        raise ValueError('two distinct dry columns required')
    if donor.ref_k!=receiver.ref_k: raise ValueError('common gas enthalpy reference required')
    species_index(species); nonnegative(mass_kg,'transferred kg')
    if not mass_kg: return donor,receiver,0.
    d,qd=gas_port(donor,species,-mass_kg)
    r,qr=gas_port(receiver,species,mass_kg,inlet_k=donor.temp_k)
    if qd!=-qr: raise ArithmeticError('inconsistent values at the two gas ports')
    return d,r,qr # signed advected reference enthalpy donor→receiver, can be negative
