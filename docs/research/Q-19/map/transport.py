#!/usr/bin/env python3
"""Finite inventory atmospheric transport scaling and identifiability controls; no climate or sorption fit."""
import argparse,json,math
from pathlib import Path
import numpy as np
from phoenix import stats
HERE=Path(__file__).resolve().parent
R=8.31446261815324;MW=.01801528;MD=.04334;G=3.71;RV=R/MW;RD=R/MD;SOL=88775.244
def mass_flat(p,T,H):
 if p<0 or T<=0 or H<0:raise ValueError('domain')
 return p*H/(RV*T)
def mass_mixed(p,T,H):
 """Uniform trace mole fraction and isothermal hydrostatic dry air below H; H=inf full column."""
 if p<0 or T<=0 or H<0:raise ValueError('domain')
 return MW/MD*p/G*(-math.expm1(-H*G/(RD*T)))
def max_layer(p,T,M):
 """Maximum uniform-VMR hydrostatic H from full finite atmospheric vapor budget."""
 if M<0:return None
 total=MW/MD*p/G
 if total==0 or M>=total:return None # unbounded by this budget; not measured
 return -RD*T/G*math.log1p(-M/total)
def diffusion(p,T):
 if p<=0 or T<=0:raise ValueError('domain')
 # Hudson 2007 eq 15 literature bracket Wallace-Sagan and International Critical Tables; both extrapolate.
 return [0.1387e-4*(T/273.15)**2*(101300/p),.1654e-4*(T/273.15)**1.5*(101300/p)]
def finite_pair(m1,m2,B1,B2,tau,dt):
 """Equal counterflow rate of dry carrier mass B1/tau; fixed dry masses, conserved trace water."""
 if min(m1,m2,dt)<0 or min(B1,B2,tau)<=0:raise ValueError('invalid')
 tot=m1+m2;d=m1-(B1/(B1+B2))*tot;k=(1+B1/B2)/tau
 dm=-d*(-math.expm1(-dt*k))
 return m1+dm,m2-dm
def transfer_needed(p_hi,p_lo,T,H,secs):
 return (mass_flat(p_hi,T,H)-mass_flat(p_lo,T,H))/secs
def quant(v):return {k:x for k,x in stats(v).items() if k!='n'}
def run(met):
 rr=met['rows'];w=[r['windMS'] for r in rr if r['windMS'] is not None];p=[r['pPa'] for r in rr if r['pPa'] is not None];Ts=[r['airK'] for r in rr if r['airK'] is not None]
 # No paired extreme extrapolation. Respect observed meteorology for D; compute at each row.
 d=[diffusion(r['pPa'],r['airK']) for r in rr if r['pPa'] is not None and r['airK'] is not None]
 windQuant=[float(x) for x in np.quantile(w,[.1,.5,.9])];T10,T50,T90=map(float,np.quantile(Ts,[.1,.5,.9]));P50=float(np.median(p))
 ds={'allMetBins':len(d),'molecularLowerM2s':stats([x[0] for x in d]),'molecularUpperM2s':stats([x[1] for x in d])}
 gmin=min(x[0] for x in d);gmax=max(x[1] for x in d)
 heights=[.03,.8,1.5,2.,10.,100.,500.,1000.,2500.,4000.]
 sizes=[10,100,1000,10000]
 ad=[dict(fetchM=L,tauSecForU10U50U90=[L/u for u in windQuant],meaning='conditional transport transit over assumed L; not measured fetch or eddy time') for L in sizes]
 dif=[dict(distanceM=h,molecularTimeSec=[h*h/(2*gmax),h*h/(2*gmin)])for h in [.03,.8,1.5,2.,10.,100.,500.,1000.]]
 porousD=[.001e-4,.4e-4,13.6e-4] # compact extreme, unconsolidated literature range
 pore=[dict(dtSec=dt,poreDiffusionFreeTracerRmsM=[math.sqrt(2*x*dt)for x in porousD],warning='no sorptive retardation or mass capacity implied')for dt in [1200,21600,SOL]]
 # Published pressure changes involve different times and height; fixed 220 K and local H as diagnostic.
 # Phoenix sol55 approximate p .01 to 1 Pa, temporal net change in local p not phase-specific flux.
 pp=[dict(site='Phoenix',condition='published sol55 illustrative endpoints, different local times',tempK=T50,pTotalPa=P50,pHiPa=1.,pLoPa=.01,columnBudgetGm2=[15.,50.],note='15 g/m² is reported diurnal column change, 50 seasonal max; not same-day fixed column stocks'),
     dict(site='Jezero dry context',condition='TES climatology PWC 5–6; day 70 ppm from published SCM, not daytime sensor',tempK=200.,pTotalPa=750.,pHiPa=.0525,pLoPa=None,columnBudgetGm2=[5.,6.]),
     dict(site='Jezero wet context',condition='CRISM seasonal PWC14.4; SCM hypothetical daytime 270 to dawn50 ppm, not measured day',tempK=200.,pTotalPa=626.,pHiPa=626*270e-6,pLoPa=626*50e-6,columnBudgetGm2=[14.4])]
 for q in pp:
  T=q['tempK'];p0=q['pHiPa'];lo=q['pLoPa']
  q['fullAtmUniformVMRGm2']=1000*mass_mixed(p0,T,math.inf)
  q['maxLocalUniformHydrostaticHeightMByBudget']=[max_layer(p0,T,v/1000) for v in q['columnBudgetGm2']]
  q['conditionalHeights']=[dict(Hm=h,localFlatMassGm2=1000*mass_flat(p0,T,h),localHydrostaticMassGm2=1000*mass_mixed(p0,T,h),flatMassReductionGm2=1000*(mass_flat(p0,T,h)-mass_flat(lo,T,h)) if lo is not None else None,flatEquivalentNetFluxMgM2h=3600*1e6*transfer_needed(p0,lo,T,h,6*3600) if lo is not None else None,compatibleWithLargestColumnBudget=1000*mass_mixed(p0,T,h)<=max(q['columnBudgetGm2']))for h in heights]
 # Constructive transport-only null: same initial local p and finite adjacent reservoir, choose lower neighbor q.
 # 6 Earth-hours, no imposed humidity reset or sorption; dimensionless tau controls.
 T=220.;H=10.;P=750.;p0=1.;init=mass_flat(p0,T,H);r0=init/(P/(RD*T)*H);B1=P/(RD*T)*H
 examples=[]
 for ratio in [1,10,99]:
  B2=B1*ratio
  for p2 in [0.,.05,1.,1.4]:
   other=mass_flat(p2,T,H*ratio)
   for tau in [3600.,21600.]:
    a,b=finite_pair(init,other,B1,B2,tau,21600.)
    p1=a*RV*T/H;p2f=b*RV*T/(H*ratio)
    ex=dict(localHeightM=H,adjacentEquivalentHeightM=H*ratio,initialLocalPPa=p0,initialAdjacentPPa=p2,tauSec=tau,dtSec=21600,initWaterGm2=1000*(init+other),finalLocalPPa=p1,finalAdjacentPPa=p2f,localMassChangeGm2=1000*(a-init),adjacentMassChangeGm2=1000*(b-other),residualKgM2=a+b-init-other,columnBudgetCompatibilityGm2={'Phoenix50g':1000*(init+other)<=50.})
    examples.append(ex)
 # Distinguish interpreting p of a point with only fixed sediment capacity, and physical exchange closure.
 return dict(schema='q19-transport-identifiability-v1',role='observational constraints / conditional transport null ONLY; never new gas or forced climate',sourceFacts={
  'Fischer2019':dict(doi='10.1029/2019JE006080',pRangePa=[.005,1.4],sol55DayNightApproxPa=[.01,1.],sensorHeightSol55M=.03,sol55_56MorningHeightM=.8,otherHeightsVary=True,sourceUsesTECP=True),
  'Tamppari2010':dict(doi='10.1029/2009JE003415',conditionalDiurnalExchangeLayerM=[500,1000],reportedColumnChangeGm2=15,ssiDaytimeMaxPWCApproxGm2=50,warning='Layer estimated from column difference and previous near-surface TECP, not a direct height measurement'),
  'TamppariLemmon2020':dict(doi='10.1016/j.icarus.2020.113624',afternoonObservations=16,lowerLayerUpToM=2500,columnFractionLowerApprox=[.25,1.],warning='Two-layer SSI spectral inversion and CRISM; lower height and fraction not universal.'),
  'Leung2024':dict(doi='10.1016/j.icarus.2023.115820',seasonalMaximumPossibleWellMixedLayerRangeM=[3500,13500],lateSeasonMeanMaximumM=7000,warning='Maximum uniform-layer height constrained by recalibrated TECP and orbital data, not same as diurnal exchange depth'),
  'Polkko2023':dict(doi='10.1029/2022JE007447',sensorHeightM=1.5,airMastHeightM=1.45,observedSubhourVariabilityAnd40mTemp=True,drySeasonPWCClimatologyGm2=[5,6],wetSeasonPWCClimatologyGm2=14.4,warning='Daytime humidity sensor retrieval generally unreliable; SCM daytime VMR is model, not observation. Paper P750hPa dry line apparent typo; 750Pa used only as labeled scaling context.'),
  'Hudson2007':dict(doi='10.1029/2006JE002815',co2BinaryDReferenceCm2s=[.1387,.1654],referenceTempK=273.15,referencePressurePa=101300,porousDCompactExtremeM2s=porousD[0],porousDUnconsolidatedRangeM2s=porousD[1:],warning='Unconsolidated simulants only; no mapped pore connectivity, retardation, moisture capacity. Low-T binary gas coefficients extrapolations.')},
 metActual=dict(windBinCount=len(w),windP10P50P90MS=windQuant,airStatsK=stats(Ts),pressureStatsPa=stats(p),p50Pa=P50,t50K=T50),moleculeDiffusion=ds,molecularDiffusionTransit=dif,conditionalHorizontalTransit=ad,porousDiffusion=pore,waterColumns=pp,finiteTransportNull=examples,
 ambiguity='m1_dot = exchange*(q2-q1) - surfaceFlux; observed p1(t) at known H,T and fixed carrier only constrains net local vapor change. Unknown q2, effective H, fetch, turbulent exchange, and saturation permit multiple flux partitions; no unique sorption mass or depth without independent flux or vertical profile. Transport toy extremes not achieved/weather predicted, no irreversible evaporation.')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('met',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
 a.out.write_text(json.dumps(run(json.loads(a.met.read_text())),indent=2,allow_nan=False)+'\n')
