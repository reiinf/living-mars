import json, math, hashlib
from pathlib import Path
import numpy as np
from model import *
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
F=json.loads((P/'forcing.json').read_text())
# Brown et al. published Table1/2 and Sec 4.3/5.4.1.
def optical():
    ri=917.;r=26.7e-6;tau=1.53;Q=2.5;dx=.197;A=1.5e12;n=54
    column=4/3*ri*r*tau/Q
    slope=column/dx
    rows=[]
    for region,f,di,rate in [('deposition',.688,.117,.079e9),('sublimation',.315,-.080,-.054e9)]:
        m=A*f*di*slope
        rows.append(dict(region=region,areaFraction=f,indexMagnitudeSigned=di,asPrintedRateKgSol=rate,reconstructedKg=m,reconstructedKgSol=m/n,
                         printedToReconstructedRate=rate/(m/n),waterEquivalentMicronsOverFullCap=m/A*1e3))
    M=sum(x['reconstructedKg'] for x in rows);netRate=sum(x['asPrintedRateKgSol'] for x in rows)
    # TES/SPICAM modern evidence is not simultaneous or identical footprint; only comparison scales.
    obs=[]
    for label,v in [('TES approximate decline (Brown cites Smith Fig5)',20),('SPICAM independent early-summer peak low',50),('SPICAM independent early-summer peak high',70)]:
        water=v*.001*A
        obs.append(dict(label=label,precipitableMicrons=v,ifSameAreaKg=water,siReconstructedFraction=M/water,
                        asPrintedNetTableFraction=netRate*n/water))
    latent=float(th.latent(200,'ice',par))
    return dict(columnAtPointBKgM2=column,denseDepthM=column/800,freshDepthM=column/100,printedDenseDepthM=.00705,
        printedDenseDepthRatio=.00705/(column/800),indexMassSlopeKgM2=slope,areaM2=A,sols=n,rows=rows,
        reconstructedNetKg=M,reconstructedNetPrecipitableMicrons=M/A*1e3,printedTableNetKg=netRate*n,
        printedTableNetPrecipitableMicrons=netRate*n/A*1e3,printedTextNetKg=.64e9*n,
        printedTextNetPrecipitableMicrons=.64e9*n/A*1e3,headlineMicrons=70,
        modernIndependentReservoirScale=obs,latentAt200Jkg=latent,reconstructedNetDepositionLatentJm2=M/A*latent,
        printedTableLatentJm2=netRate*n/A*latent,printedTextLatentJm2=.64e9*n/A*latent,
        opticalMassNotIndependentMeasurement=True)
def main():
    ins=np.array([r['toa85'] for r in F['rows']]);results=[]
    # Finite NET heat scenarios as a seasonal shape only. Normalize by peak; negative winter heat loss is explicit.
    # No claim that these net fluxes follow from current IX atmosphere or present observed cap.
    for amp in (0.,10.,30.):
        q=amp*(ins/max(ins)-.4)
        for dz in (.5,.25):
            try:r=simulate(q,dz=dz);r['records']=[r['records'][i] for i in range(0,len(q),15)]+[r['records'][-1]]
            except ValueError as e:r=dict(rejected=str(e))
            r.update(amplitudeWm2=amp,columnCase='compact20m',requestedDzM=dz);results.append(r)
    for amp,dz in ((10.,.25),(30.,.25),(30.,.125),(30.,.0625)):
        q=amp*(ins/max(ins)-.4)
        try:r=simulate(q,dz=dz,scale=.25);r['records']=[r['records'][i] for i in range(0,len(q),15)]+[r['records'][-1]]
        except ValueError as e:r=dict(rejected=str(e))
        r.update(amplitudeWm2=amp,columnCase='quarter-conductivity sensitivity',requestedDzM=dz);results.append(r)
    # A finite warm pulse near the phase boundary to validate nonzero melt and refreeze.
    q=np.r_[np.full(30,40.),np.full(30,-40.)]
    for dz in (.5,.25,.125,.0625):
        r=simulate(q,dz=dz,Ti=260);r['records']=[r['records'][i] for i in (0,14,29,44,59)]
        r.update(amplitudeWm2=40.,columnCase='warm finite 30d heat+30d cooling test',requestedDzM=dz);results.append(r)
    controls=[fourier(depth=4.,dz=z,period=2e6,cycles=8) for z in (.2,.1,.05)]
    zero=simulate(np.zeros(10),depth=2.,dz=.25)
    assert zero['peakLiquidKgM2']==0 and abs(zero['energyResidualJm2'])<1e-8
    for r in results:
        if 'rejected' in r:continue
        assert r['peakLiquidKgM2']<=r['initialWaterKgM2'] and abs(r['energyResidualJm2'])<.01 and r['peakLiquidKgM2']<=r['q48PositiveOnlyMeltBoundKgM2']+1e-5
    assert controls[-1]['normalizedL2']<controls[0]['normalizedL2']
    capA=1.5e12; full=stockN=pw.stock(pw.NORTH,.9); massTop=capA*20*rho
    return dict(schema='Q51-polar-water-finite-thermal-and-observation-audit-v1',
        inputs={str(p.relative_to(P.parent)):sh(p) for p in (P/'forcing.json',P.parent/'Q-11/carbon/twolayer.mjs',P.parent/'Q-16/ice/README.md',P.parent/'Q-17/README.md',P.parent/'Q-18/README.md',P.parent/'Q-30/polar/README.md',P.parent/'Q-48/planet-water/model.py',P.parent/'Q-45/thermo/thermo.py')},
        optical=optical(),geometry=dict(capAreaScenarioM2=capA,northGeologicVolumeM3=pw.NORTH,conditionalNorth90PercentIceKg=full,fullCompact20mOnSameAreaKg=massTop,
        ratioTopToNorthScenario=massTop/full,topColumnNotMapped=True),fourierControls=controls,cases=results)
if __name__=='__main__':print(json.dumps(main(),indent=2,allow_nan=False))
