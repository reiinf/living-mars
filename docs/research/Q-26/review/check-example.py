"""Independent actual IX age example audit. Source coefficients matched to Jones & Christian 1937.
Use independent Decimal front/solutes and static compression oracle from oracle.py.
"""
import json,sys,math
from scipy.optimize import brentq
from oracle import expected,sealed,d,close

def warm(T,m):
 q=T/25.;a=(.99987,.04605,-.00307);b=(.997074,.041882,-.001878);A=(.00448,.018923,.025284);B=(.00670,.07620,.01291)
 aa=[(1-q)*x+q*y for x,y in zip(a,b)];bb=[(1-q)*x+q*y for x,y in zip(A,B)]
 rho=lambda c:aa[0]+aa[1]*c+aa[2]*c**1.5
 # reverse solve density/molarity using independent brentq; c is mol/L, m mol/kg solvent.
 c=0. if m==0 else brentq(lambda c:c/(rho(c)-.05844277*c)-m,0.,1.1,xtol=1e-14)
 eta=1+bb[0]*math.sqrt(c)+bb[1]*c+bb[2]*c*c;mu=.00179**(1-q)*.00089**q
 return dict(densityKgM3=1000*rho(c),viscosityPaS=mu*eta,molarityMolL=c,relativeViscosity=eta,pureViscosityPaS=mu,pureDensityKgM3=1000*aa[0])

j=json.load(open(sys.argv[1]));N=0;M=0;maxerr={};
def cmp(key,x,y,t=1e-10):
 global N
 e=abs(float(x)-float(y));maxerr[key]=max(maxerr.get(key,0),e);N+=1
 assert close(x,y,t,t),(key,x,y)
for ex in j['example']:
 r=ex['row'];phase=ex['classification'];
 if phase!='conditional-warm-exposed':assert all(x is None for x in ex['outcomes'].values());continue
 fluid=warm(r['groundC'],r['saltMolal']);W=r['exposedWaterKg'];S=r['dissolvedSaltKg']*W/r['waterKg'];vapor=611.657*math.exp(2500/.4615*(1/273.16-1/(273.15+r['groundC'])))
 for mode,o in ex['outcomes'].items():
  M+=1
  for key,val in fluid.items():cmp('fluid.'+key,val,o['fluid'][key]);
  inp=j['scenarioInputs'][mode];p=dict(directionDownCos=1.,externalDiffPa=0.,headMode='falling',imposedHeadM=0.,connected=True,gasVent='open',allowUnsupportedTension=False,**{k:v for k,v in inp.items() if k not in ['directionDownCos','connected']});p.update(directionDownCos=inp.get('directionDownCos',1),connected=inp.get('connected',True),ambientPa=r['ambientPa'],vaporPa=vapor,densityKgM3=fluid['pureDensityKgM3'] if inp.get('pureFluidCoefficients') else fluid['densityKgM3'],viscosityPaS=fluid['pureViscosityPaS'] if inp.get('pureFluidCoefficients') else fluid['viscosityPaS']);s=dict(frontM=0.,donorWaterKg=W,donorSaltKg=S,donorTracerMol=0.,receiverWaterKg=0.,receiverSaltKg=0.,receiverTracerMol=0.)
  z,flux,support,tension,*_=expected(p,s,d(inp['seconds']));cmp('frontM',z,o['frontM']);cmp('transferWaterKg',flux[0],o['transferWaterKg']);cmp('transferSaltKg',flux[1],o['transferSaltKg']);cmp('donorFraction',float(flux[0])/W,o['donorFraction']);cmp('remainingWater',W-float(flux[0]),o['donorRemainingKg']);cmp('remainingSalt',S-float(flux[1]),o['saltRemainingKg']);
  G=p['areaM2']*p['deltaTheta']*p['depthM'];zz,V,P=sealed(p,s,G);cmp('sealedStaticWater',float(V)*p['densityKgM3']*W/(W+S),o['sealedStaticMaximumWaterKg']);cmp('sealedPressure',P,o['sealedGasPressureAtLimitPa'],1e-8);zz,V,P=sealed(p,s,2*G);cmp('sealedTwiceGasStaticWater',float(V)*p['densityKgM3']*W/(W+S),o['sealedTwiceGasStaticMaximumWaterKg']);assert support==o['gate']['supported']
# independent water reference measurement (primary Swindells/Coe/Godfrey 1952, 0.010019 poise)
mu20=warm(20.,0.)['viscosityPaS'];ref=.0010019
print(json.dumps({'scenarioChecks':M,'scalarComparisons':N,'maxAbsErrors':maxerr,'independentPureWater20CControl':{'primary':'https://nvlpubs.nist.gov/nistpubs/jres/048/1/V48.N01.A01.pdf','observedPaS':ref,'scenarioLogInterpolatedPaS':mu20,'relativeBiasPercent':100*(mu20/ref-1),'scope':'20 C / atmospheric pure water, error not site uncertainty'}},indent=2))
