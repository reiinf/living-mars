#!/usr/bin/env python3
"""Independent literature bounds: facts and conditional algebra, never a calibrated constitutive law."""
import argparse,json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent
def run(rows):
 # Literature references: direct-site analogs, neither at studied southern belt.
 cv=[1211*630.,1.05e6]
 iv=[min(r['q17NightTES']['upperApparentMean'] for r in rows),max(r['q17NightTES']['upperApparentMean'] for r in rows)]
 sol=88775.244
 delta=[iv[0]/cv[1]*math.sqrt(sol/math.pi),iv[1]/cv[0]*math.sqrt(sol/math.pi)]
 # e^(-d/delta) is attenuation for a homogeneous semi-infinite response, not an inverse depth bound.
 a=lambda m:[math.exp(-m/d) for d in delta]
 # Values from independent primary paper Table 4; select all 3 sites in 50–60S.
 # Table coordinates are planetographic, not directly the Q17 latitudes; no spatial co-registration assumed.
 spots=[
 dict(tableRow=12,latGraphic=-57.31,lonEast=47.20,depthCm={'SWIM23':35.,'BF08':51.,'PQ19':55.},neutronWEHwtPercent=40,neutronDepthCm=20,localDepthUpperCm=100,localDepthExactCm=None),
 dict(tableRow=13,latGraphic=-57.51,lonEast=89.80,depthCm={'SWIM23':8.8,'BF08':18.,'PQ19':37.},neutronWEHwtPercent=76,neutronDepthCm=8.4,localDepthUpperCm=100,localDepthExactCm=None),
 dict(tableRow=14,latGraphic=-57.66,lonEast=125.17,depthCm={'SWIM23':19.,'BF08':37.,'PQ19':68.},neutronWEHwtPercent=61,neutronDepthCm=16,localDepthUpperCm=None,localDepthExactCm=21)]
 for s in spots:
  ds=list(s['depthCm'].values());s['crossMethodDepthRatio']=max(ds)/min(ds);s['crossMethodSpreadCm']=max(ds)-min(ds)
 return dict(schema='q18-primary-constraints-v1',role='site analogs + comparative inverse solutions, not uniform spatial priors',literature=[
 dict(doi='10.1029/2021JE006861',name='Grott et al. InSight HP3 thermal measurements',kWmK=.039,kUncertainty=.002,probedDepthM=[.03,.37],soilBulkDensityAnalogKgM3=1211.,specificHeatAssumedJkgK=630.,comment='Density and cp used here from published InSight analyses; local and conditional; not new independent Cv measurements for south.'),
 dict(doi='10.1029/2009JE003420',name='Zent et al. Phoenix TECP',kWmK=.085,CvJm3K=1.05e6,comment='Independent in-situ heating experiment in northern polar soil'),
 dict(doi='10.1029/2011JE003805',name='Piqueux and Christensen T-dependent substrate response',modelTempK=[150,315],basaltSpecificHeatRatioApprox=1.75,co2GasConductivitySlipRegimeWmK=[.006,.019],cementedIIncreaseFraction=[.10,.20],looseIChangeMagnitudeApprox=.8,comment='Ratios are theoretical/laboratory-informed across conditions; not actual sector temperatures or bounds at fixed grain size. Do not equate pure gas k to bulk k. No universal extrapolation to denser Mars.'),
 dict(doi='10.1029/2008JE003308',name='Unconsolidated substrate',comment='Gas conduction depends on pore pressure, grain size, porosity, temperature, composition; cannot solve all with I alone.'),
 dict(doi='10.1029/2008JE003309',name='Cemented substrate',cementVolumeFractionPercent=[.01,1.],conductivityFactorApprox=[3.,8.],comment='Different cementation geometry; sensitivity result, not a sector-specific measurement.'),
 dict(doi='10.1016/j.icarus.2007.05.013',name='Putzig and Mellon ATI heterogeneity',comment='Observed multiannual ATI variation can arise from upper dry layers, lower high-I layers, laterally mixed dust/sand/rock and slope aspects. Absolute ATI not unique true I.'),
 dict(doi='10.3847/PSJ/ae7b38',name='Sizemore et al. 2026 three-map thermal detectability, Table 4',comment='All southern 50–60° spot comparisons below; no-data and inverse-model depth distinct from true local thickness. SWIM and BF use related TES data; not three statistically independent instruments.')],
 analogCvRangeJm3K=cv,nightSectorApparentIRange=iv,conditionalKRangeWmK=[iv[0]**2/cv[1],iv[1]**2/cv[0]],homogeneousDiurnalSkinRangeM=delta,solPeriodS=sol,homogeneousOneWayAttenuationRanges={str(d):a(d) for d in [.03,.06,.12]},iceScarpComparisons=spots,identifiability=dict(dryVeneerDepthRangeM=None,reason='No direct sector-specific depth measurement for high-I over low-I dry veneer. 3/6/12cm are sensitivity cases only. PQ19, SWIM, BF08 assume distinct ice-consistent deeper boundary. No interpretation as identical interface.',allowedDiagnoses=['homogeneous dry sector columns with apparent upper I; conditional not validated','high-over-low dry-layer family, thickness not observed','low-over-high dry/pore-ice/rock conditional interface with independent support and temperature response','lateral dry mixtures and unresolved slopes as explicit alternatives'],forbiddenInference=['new water mass','known all-surface ice depth','depth selection by seasonal dry-ice mass agreement','SWIM score as probability or composition purity']))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(run(json.loads((HERE/'substrate.json').read_text())['sectors']),indent=2,allow_nan=False)+'\n')
