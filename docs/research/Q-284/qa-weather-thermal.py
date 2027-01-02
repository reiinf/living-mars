"""Reconstruct zero-residue snow energy directly from native Q192/Q220 archived
states, not Q283's generated offE. Both native and hypothetical no-fall dry
surface are checked for zero water, no vapour deposition via pressure/sat law.
"""
import json,numpy as np,hashlib
from pathlib import Path
p=Path(__file__).resolve().parent;r=p.parent/'Q-283';actual=json.loads((r/'thermal.json').read_text())
cases={'coarse':['Q-192/coarse-first.npz'],'refined':['Q-192/refined-first.npz','Q-192/refined-last.npz'],'carrier50':[f'Q-220/carrier-{x}.npz' for x in range(1,5)]}
A=np.load(p.parent/'Q-53/mesh-320.npz')['meshArea'].astype(np.longdouble);R=json.loads((p.parent/'Q-59/results.json').read_text())['dryR'];Cs=40000.;G=3.71;Rv=461.5
checks=0;outputs={}
def ck(b,msg):
 global checks
 if not np.all(b):raise AssertionError(msg)
 checks+=np.size(b)
for kind,files in cases.items():
 M=np.longdouble(0);E=np.longdouble(0);n=0;maxGap=-np.inf
 for fn in files:
  f=np.load(p.parent/fn);A0=f['groundCohortI'].sum(axis=1);pre=f['q0']+f['mix_dq']+f['fall_dq']+f['rad_dq'];old=f['s0'][:,0];new=f['s'][:,0];groundChange=-np.sum(f['ground_dq'][:,:,4],axis=1);openingE=f['s'][:,1]-groundChange
  # The off branch is initially dry: Ts=E/Cs, and if vapour pressure < saturation
  # mass transfer will be exactly zero (there is no donor water for evaporation).
  T=openingE/Cs;q=pre[:,0];pv=G*pre[:,:,0].sum(axis=1)*Rv*q[:,6]/(R*(q[:,0]-q[:,5])+Rv*q[:,6]);sat=np.exp(9.550426-5723.265/T+3.53068*np.log(T)-.00728332*T)
  mask=(old==0)&(new==0)&(A0>0)
  # No unnecessary unsupported shape here: actual dry cases remain ice-range.
  ck((T[mask]>=155)&(T[mask]<273.16),'bounded dry opening temp')
  ck(pv[mask]<=sat[mask]+1e-10,'counterfactual dry no deposition')
  ck(f['deposited'][mask]==0,'actual no gas deposition')
  ck(abs(A0[mask]-f['evaporated'][mask])<1e-14,'all snowfall reexported')
  ck(groundChange[mask]<=1e-7,'cooling no residue')
  n+=int(mask.sum());M+=A@np.where(mask,A0,0.).astype(np.longdouble);E+=A@np.where(mask,groundChange,0.).astype(np.longdouble)
  maxGap=max(maxGap,float(np.max(pv[mask]-sat[mask])))
 ref=actual['cases'][kind]
 ck(n==ref['events'],'event count')
 ck(abs(float(M)-ref['arrivedAndReexportedKg'])<.01,'global mass')
 # Independent difference accumulated from native q45 energy packets, not E subtraction.
 # Subtracting two O(10^7) surface energies incurs ulp noise. Sum over global cell
 # areas ~1e14 m²; require <2e5 J and <1e-9 relative at 1e14 J scale.
 err=abs(float(E)-ref['zeroResidueConditionalGroundEnergyDeltaJ'])
 ck(err<2e5 and err/abs(float(E))<1e-9,'sum raw transfer energy vs recorded correction')
 outputs[kind]={'events':n,'nativeEnergyJ':float(E),'massKg':float(M),'differenceFromQ283ReportedJ':err,'coolingJkg':float(-E/M),'maxPressureMinusIceSaturationPa':maxGap}
out={'status':'PASS','checks':checks,'cases':outputs,'testedThermalReportSHA':hashlib.sha256((r/'thermal.json').read_bytes()).hexdigest()}
(p/'weather-thermal-results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
