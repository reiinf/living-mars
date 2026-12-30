"""Independent finite warm+ice parcel energy/phase and cold entropy oracle."""
import numpy as np,sys,json,importlib.util
from pathlib import Path
from dataclasses import replace
P=Path(__file__).parent
sp=importlib.util.spec_from_file_location('q45_cold_thermo_holdout',P/'thermo/thermo.py');q=importlib.util.module_from_spec(sp);sys.modules[sp.name]=q;sp.loader.exec_module(q)
rng=np.random.default_rng(20261230);p=q.Parameters(Tmin=155,Tmax=310)
Tmax=0.;Er=0.;phaseErr=0.;massErr=0.;ng=0;labels={}
for j in range(90):
    # Construct a finite *equilibrium* target from independent scalar gas pressure,
    # then invert the resulting energy. Includes all vapor, ice, liquid, and mixed plateau.
    T=float(rng.uniform(162,306));d=float(rng.uniform(80,4000));w=float(rng.uniform(.0001,30))
    if j%3==0: d=float(rng.uniform(2500,4000));w=float(rng.uniform(300,1000));T=float(rng.uniform(275,295))
    s=d+w
    kind='ice' if T<q.TM else 'liquid'
    if j%5==0:T=q.TM
    k='ice' if T<q.TM else 'liquid'
    es=float(q.psat(T,k));den=p.g*s-es
    v=w if den<=0 else min(w,p.R*d*es/(p.Rv*den))
    i=(w-v) if kind=='ice' else 0.;l=w-v-i
    if T==q.TM:
        i=(w-v)*rng.uniform(.02,.98);l=w-v-i
    # Compute enthalpy in native q reference, avoid inadmissible phase function.
    H=p.cp*d*T+v*float(q.phase_enthalpy(T,'vapour',p))
    if i:H+=i*float(q.phase_enthalpy(T,'ice',p))
    if l:H+=l*float(q.phase_enthalpy(T,'liquid',p))
    X,V,I,L=q.warm_equilibrium(s,w,H,p)
    H2=p.cp*d*X+V*float(q.phase_enthalpy(X,'vapour',p))
    if I:H2+=I*float(q.phase_enthalpy(X,'ice',p))
    if L:H2+=L*float(q.phase_enthalpy(X,'liquid',p))
    Tmax=max(Tmax,abs(X-T));Er=max(Er,abs(H2-H)/max(1.,abs(H)));phaseErr=max(phaseErr,abs(V-v),abs(I-i),abs(L-l));massErr=max(massErr,abs(V+I+L-w))
    label='triple-mixed' if I and L else ('ice' if I else 'liquid' if L else 'gas')
    labels[label]=labels.get(label,0)+1
# Independent derivative d(h_v-h_c)/dT and entropy compatibility with pressure reference.
errs={}
for kind,lo,hi in [('ice',156.,272.8),('liquid',273.3,309.)]:
 T=np.linspace(lo,hi,151);dt=1.e-3
 hv=lambda x:q.phase_enthalpy(x,'vapour',p);hc=lambda x:q.phase_enthalpy(x,kind,p)
 dh=(hc(T+dt)-hc(T-dt))/(2*dt)
 ds=(q.phase_entropy(T+dt,kind,p)-q.phase_entropy(T-dt,kind,p))/(2*dt)
 errors=[float(np.max(abs(dh-q.phase_cp(T,kind,p))/np.maximum(1,abs(dh)))),float(np.max(abs(ds-q.phase_cp(T,kind,p)/T)/np.maximum(1,abs(ds))))]
 errs[kind]=errors
print(json.dumps(dict(seed=20261230,cases=90,phaseCases=labels,maxTemperatureErrorK=Tmax,maxEnergyRelative=Er,maxPhaseMassErrorKgM2=phaseErr,maxMassResidual=massErr,finiteDifferenceCaloricEntropyRelative=errs),indent=2))
assert all(labels.get(k,0)>0 for k in ('ice','liquid','triple-mixed','gas'))
assert Tmax<2e-8 and Er<1e-12 and phaseErr<1e-6 and massErr<1e-10
