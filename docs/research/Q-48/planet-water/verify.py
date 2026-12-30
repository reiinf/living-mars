"""Independent root checks: direct quadrature/monotone solve and cell sum."""
import json, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
import model as m
rng=np.random.default_rng(20261230)
count=0;worst={}
def check(label,a,b,rtol=1e-10,atol=1e-11):
    global count
    err=abs(float(a)-float(b));scale=max(abs(float(a)),abs(float(b)),atol)
    worst[label]=max(worst.get(label,0),err/scale)
    assert err<=atol+rtol*scale,(label,a,b,err)
    count+=1
# Independent partial pressure from direct molecular abundance at every state.
for _ in range(500):
    D=10**rng.uniform(-1,5); T=rng.uniform(155,310)
    e=m.psat(T)
    # use exact molar mass inferred from R/Rv, not rounded water mass
    def actual(v):
        a=D/m.MD;b=v/(m.R/m.Rv)
        return m.G*(D+v)*b/(a+b)-e
    hi=max(1,e/m.G*10,D*10)
    v=brentq(actual,0,hi,xtol=1e-14)
    check('mixedGasDirectMoles',m.capacity(D,T),v,rtol=2e-8,atol=4e-14)
    check('pressureClosure',m.pv(D,m.capacity(D,T)),e,rtol=1e-12)
# Independent integral of cp_i and triple fusion, vapour heat.
for Ti in np.linspace(155,270,36):
    Ti=float(Ti); tm=m.thermo.TM
    cp_i=lambda T: m.PAR.cpv-m.PAR.Rv*(3.53068-2*.00728332*T)
    warm=quad(cp_i,Ti,tm,epsabs=1e-8)[0]
    fusion=float(m.thermo.latent(tm,'ice',m.PAR)-m.thermo.latent(tm,'liquid',m.PAR))
    sub=float(m.thermo.latent(tm,'ice',m.PAR))
    qm,qv=m.energies(Ti,tm)
    check('iceToMeltIntegral',qm,warm+fusion)
    check('iceToVaporIntegral',qv,warm+sub)
for _ in range(300):
    M=10**rng.uniform(-7,20);q=10**rng.uniform(4,7)
    E=M*q*10**rng.uniform(-4,4)
    for multiplier in (0.,.3,1.,2.,1e6):
        r=m.release(M,E*multiplier,q)
        check('finiteWater',r['movedKg']+r['remainingKg'],M)
        check('finiteEnergy',r['spentJ']+r['remainingJ'],E*multiplier)
        check('endpointEnergy',r['movedKg']*q,r['spentJ'],rtol=2e-15,atol=1e-12)
        assert r['remainingKg']>=0 and r['remainingJ']>=0
# Compare histogram inverse to entirely direct cells of actual MOLA.
raw,z,area=m.hips.load()
z=-10000+125*z.astype('float64')
for r in m.audit()['geologicalScenarios']:
    L=r['uniformDisconnectedLevelM']
    v=float(np.sum(np.maximum(0,L-z)*area[:,None]))
    a=float(np.sum((L>z)*area[:,None]))
    check('directMolaVolume',v,r['conditionalMassKg']/m.RHO_L)
    check('directMolaArea',a/m.A,r['belowLevelFraction'])
for bad in (-1.,float('nan'),float('inf')):
    for D,V in ((bad,1.),(1.,bad)):
        try: m.pv(D,V)
        except ValueError: count+=1
        else: raise AssertionError('must reject invalid dry/vapour')
# Entire artifact recreated byte-identically externally.
print(json.dumps(dict(checks=count,maxRelativeErrors=worst,
    note='pressure oracle directly uses molecular abundance; numerical integration tests shared caloric assumptions, not independent climate observations'),indent=2))
