"""Finite conditional polar ice energy and atmospheric storage budget.
Nothing here assigns a water source or changes IX. Q45 enthalpy and Q46 MOLA used as-is.
"""
import json, sys, math, hashlib
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parents[1]/'Q-45'/'thermo'))
import thermo
sys.path.insert(0,str(P.parents[1]/'Q-46'/'hypsometry'))
import importlib.util
_spec=importlib.util.spec_from_file_location('q46_hypsometry',P.parents[1]/'Q-46'/'hypsometry'/'model.py')
hips=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(hips)
A=4*math.pi*hips.R**2
G=3.71; R=8.31446261815324; Rv=461.5; RHO_I=917.; RHO_L=1000.
PAR=thermo.Parameters(Tmax=310.)
SNAP=json.loads((P/'snapshot.json').read_text())
MD=SNAP['atmosphere']['diagnostics']['meanMolarMass']/1000
RD=R/MD
# Geologic material volume, not verified ice mass, not added to model.
NORTH=821000e9; SOUTH=[1.4e15,1.6e15,1.8e15]
# Strictly scenario volume fractions: no mass/volume interpretation of published dust %.
def stock(v,f):
    if not(math.isfinite(v) and v>=0 and 0<=f<=1): raise ValueError('volume/fraction')
    return v*f*RHO_I
def psat(T):
    return float(thermo.psat(T,'ice' if T<thermo.TM else 'liquid'))
def pv(D,V):
    if not all(math.isfinite(x) for x in (D,V,D+V)) or D<0 or V<0 or D+V<=0: raise ValueError('finite dry/vapour')
    return G*(D+V)*Rv*V/(RD*D+Rv*V)
def capacity(D,T):
    """Uniform vertically mixed gas, dry stock fixed, surface partial pressure=e.
    Not a real vertical profile, not a bound for stratified atmosphere.
    """
    if not(math.isfinite(D) and D>0):raise ValueError('dry stock')
    x=psat(T)/G
    b=D-x;c=x*RD/Rv*D
    disc=math.hypot(b,2*math.sqrt(c))
    return 2*c/(disc+b) if b>=0 else (disc-b)/2
def energies(Ti,Tv):
    if Ti>thermo.TM:raise ValueError('ice initial T')
    h0=float(thermo.phase_enthalpy(Ti,'ice',PAR))
    tm=thermo.TM
    hm=float(thermo.phase_enthalpy(tm,'liquid',PAR))
    hv=float(thermo.phase_enthalpy(Tv,'vapour',PAR))
    if hm<=h0 or hv<=h0:raise ValueError('enthalpy')
    return hm-h0,hv-h0
def release(M,E,q):
    if not all(math.isfinite(x) for x in (M,E,q)) or M<0 or E<0 or q<=0:raise ValueError('finite packet')
    moved=min(M,E/q)
    # exact clamp against round-off; no new reservoirs or negative energy
    spent=min(E,moved*q)
    return dict(initialKg=M,movedKg=moved,remainingKg=M-moved,initialJ=E,spentJ=spent,remainingJ=E-spent)
def audit():
    raw,z,area=hips.load(); heights,areas=hips.pieces(z,area)
    D=SNAP['pressurePa']/G
    Tbase=SNAP['tempC']+273.15
    invs=[]
    for f in (.1,.5,.9,1):
      for s in SOUTH:
        m=stock(NORTH+s,f)
        gel=m/(RHO_L*A)
        level=hips.inverse(m/RHO_L,heights,areas)
        v,a=hips.at(level,heights,areas)
        invs.append(dict(iceVolFraction=f,northMaterialM3=NORTH,southMaterialM3=s,conditionalMassKg=m,
                         geometricAllMeltGELm=gel,uniformDisconnectedLevelM=level,belowLevelFraction=a/A,
                         geometricVolumeClosure=(v-m/RHO_L)/(m/RHO_L)))
    caps=[]
    for T in (180.,200.,220.,240.,Tbase,273.16,285.,300.):
      v=capacity(D,T)
      caps.append(dict(TK=T,surfaceSaturationPa=psat(T),mixedVaporColumnKgM2=v,planetVaporKg=v*A,
                       waterEquivalentDepthM=v/RHO_L,waterWeightPressurePa=G*v,totalWeightPressurePa=G*(D+v),
                       approximatePureWaterWeightColumnKgM2=psat(T)/G,
                       closure=(pv(D,v)-psat(T))/psat(T),phase='ice' if T<thermo.TM else 'liquid'))
    # Finite energy packets: scenario cap footprint 0.1% or 1% globe, local NET heat already
    # delivered to ice, no implied availability, no arbitrary auto-addition to IX.
    # Compare endpoint paths at same energy, not extra condensation latent credit.
    rhoM=stock(NORTH+SOUTH[1],.9)
    rows=[]
    for Ti in (180.,220.,250.):
      qm,qv=energies(Ti,thermo.TM)
      for f_area in (.001,.01):
        for F in (0.,1.,10.,100.):
          for days in (30.,365.,36525.):
            E=F*A*f_area*days*86400
            for path,q in [('melt-to-triple',qm),('vapour-to-triple',qv)]:
              r=release(rhoM,E,q)
              r.update(TinitialK=Ti,netDeliveredFluxWm2=F,activeAreaFraction=f_area,earthDays=days,path=path,
                       energyPerKgJ=q,globalEquivalentMobilizedM=r['movedKg']/(A*RHO_L),mobilizedFraction=r['movedKg']/rhoM,
                       vaporStorageAtCurrentMeanKg=capacity(D,Tbase)*A if path.startswith('vapour') else None)
              rows.append(r)
    return dict(schema='Q48-planet-water-conditional-v1',snapshotUTC=SNAP['utc'],dryPressurePa=SNAP['pressurePa'],dryMolarMassKgMol=MD,
               dryColumnKgM2=D,meanModelTK=Tbase,planetAreaM2=A,topographySha256=hashlib.sha256(raw).hexdigest(),
               geologicalScenarios=invs,uniformMixedSaturation=caps,finiteHeatScenarios=rows)
if __name__=='__main__':print(json.dumps(audit(),indent=2,allow_nan=False))
