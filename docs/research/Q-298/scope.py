"""Independent graph-consistency, withheld pressure readouts and the hot
Q282/Q290 contact scope audit. No arbitrary resistance added to model."""
from pathlib import Path
import hashlib,json,numpy as np,math
P=Path(__file__).resolve().parent;D=P.parent
M=json.loads((P/'measurements.json').read_text());source={r['color']:r for r in M['conductivity']};alpha={r['color']:r for r in M['diffusivity']};cp={(r['rho'],r['band']):r for r in M['cp']}
LOO=[];CONS=[]
for color,r in source.items():
 points=r['rows'];rho=r['rho'];band=r['band'];anchor=cp[rho,band];cpval=anchor['cp_JkgK'];ref={x['P_Pa']:x for x in alpha[color]['rows']}
 for i,v in enumerate(points):
  p=v['P_Pa'];a=ref[p]['value'];derived=v['value']/(rho*cpval);CONS.append(dict(rho=rho,band=band,P=p,k=v['value'],cpCluster=cpval,cpClusterT=anchor['T_K'],conductivityTBand=r['Tband'],derivedAlpha=derived,plottedAlpha=a,relativeDifference=(derived-a)/a))
  if i and i<len(points)-1:
   # Withhold the interior pressure; prediction from two adjacent retained
   # points, no extrapolation of endpoints, no learned temperature law.
   left,right=points[i-1],points[i+1];pred=left['value']+(right['value']-left['value'])*(p-left['P_Pa'])/(right['P_Pa']-left['P_Pa']);LOO.append(dict(rho=rho,band=band,P=p,kObserved=v['value'],kPredicted=pred,absoluteError=abs(pred-v['value']),relativeError=(pred-v['value'])/v['value'],readoutUncertainty=v['readoutUncertainty'],trainingP=[left['P_Pa'],right['P_Pa']]))
# Actual original state/geometry, not a new experiment or a fitted Rc.
sourceMeta=next(r for j in (D/'Q-188').glob('results-*.json')for r in json.loads(j.read_text())['cases']if r['label']=='large_hot');src=sourceMeta['source'];orig=np.load(D/'Q-188/large_hot.npz');assert hashlib.sha256((D/'Q-188/large_hot.npz').read_bytes()).hexdigest()==sourceMeta['archiveSHA'];pressure=3.71*float(np.sum(orig['Q'][0,:,0]));sourceAlpha=src['k']/(src['rho']*src['cp']);Rg=.5*src['bottomDz']/src['lambdaSoil'];Rs=.5*(src['depth']/src['n'])/src['k'];contact=[];cases=[]
# Finite resistance formula only: each face half-cell assumed as in Q290.
# If a nonnegative thermal contact resistance were present, cold-side face
# <=Tlim requires Radd >= Rg*(Th-Td)/(Tlim-Td)-Rg-Rs. This is diagnostic
# and grid-dependent, does NOT identify physical insulation or allow a retry.
for idx in (0,2,4):
 Td=float(orig['TD'][0,idx]);Th=float(orig['T'][0]);face=(Rs*Td+Rg*Th)/(Rg+Rs)
 for ref in (1,2,4):
  if idx!=4 and ref!=1:continue
  rg=Rg/ref
  for limit in (350.,303.3752417794971,294.9806576402321):
   needed=max(0.,rg*(Th-Td)/(limit-Td)-rg-Rs);flux=(Th-Td)/(Rs+rg+needed);coldFace=Td+flux*rg;assert coldFace<=limit+1e-10
   contact.append(dict(index=idx,refinement=ref,oldColdNodeK=Td,oldHotNodeK=Th,limitK=limit,Rg=rg,Rs=Rs,neededExtraResistance_m2K_W=needed,fluxAtLimit_Wm2=flux,faceAtLimitK=coldFace,previousNoExtraFaceK=(Rs*Td+rg*Th)/(Rs+rg),note='conditional inherited resistance algebra; grid-dependent, not a measured contact or admissible Q290 continuation'))
for j in sorted((D/'Q-282').glob('*.json')):
 if j.name in ('summary.json','verification.json','restart-verification.json'):continue
 a=json.loads(j.read_text());f=j.parent/a['file'];assert hashlib.sha256(f.read_bytes()).hexdigest()==a['sha'];b=np.load(f)
 if not a['source']:continue
 Td=np.r_[b['initialTD0'][0,a['index']],b['TD0'][:,0,a['index']]];Th=np.r_[b['initialT0'][0],b['T0'][:,0]];assert np.all(Td<350.)
 req=np.maximum(0,Rg*(Th-Td)/(350.-Td)-Rg-Rs);check=Td+(Th-Td)*Rg/(Rg+Rs+req);assert np.max(check)<=350.+1e-10
 cases.append(dict(name=a['name'],states=len(Td),minNeeded_m2K_W=float(req.min()),maxNeeded_m2K_W=float(req.max()),initialNeeded_m2K_W=float(req[0]),lastNeeded_m2K_W=float(req[-1])))
# Gauge negligible gas heat capacity relative to solid in the *cold coupon*;
# not a full pressure/gas dynamics model. Conservative whole-void upper
# bound uses ideal CO2, cp bound 1000 J/kgK at 245-292K and phi<=1.
gasCvBound=1000.*1000./(188.9*245.);solidMin=min(r['rho']*r['cp_JkgK']for r in M['cp']);gasRatio=gasCvBound/solidMin
rr=dict(source='Nagihara et al. (2022), public figures 12–14, relative graphical consistency only',pressureLOO=LOO,alphaConsistency=CONS,contact=dict(originalPressurePa=pressure,MMSMaxPa=1000.,ratio=pressure/1000.,originalHotK=float(orig['T'][0]),originalColdNodesK=orig['TD'][0].tolist(),originalSourceAlpha_m2s=sourceAlpha,denseBasaltGlassAlphaContrastRange_m2s=[.38e-6,.46e-6],geometryResistance=contact,acceptedQ282Resistance=cases,primaryProbeFigureCR_m2KW=[.0017,.0042],primaryProbeNote='public Nagihara figures6,8 model values for needle probe, not large hot contact; no pressure labels read from figures',sphericalRoomMMS2_2025=dict(R_K_W=5.7,radius_m=.005,nominalFullSphereAreaEquivalent_m2KW=5.7*4*math.pi*.005**2,notTransferable=True)),conditionalCouponGasCvBound=gasCvBound,conditionalCouponGasCvRatioBound=gasRatio,noGo='source/contact/pressure/geometry/chemistry not jointly supported; no Rc chosen, no hot extrapolation')
(P/'scope-results.json').write_text(json.dumps(rr,indent=2,allow_nan=False)+'\n');print(json.dumps(rr,indent=2))
