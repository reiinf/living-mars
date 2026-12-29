"""Audit the candidate's actual exported numbers against a species-amount oracle and primary curves, independent of the JS implementation.
Usage: python verify-export.py path/to/results.json [out.json].
"""
from independent import psolve,warm_k
import json,sys,math,pathlib,hashlib,datetime
H={0:[1]*7,.02:[.761,.763,.760,.759,.759,.752,.751],.03:[.723,.732,.726,.725,.725,.717,.715],
 .21:[.560,.559,.557,.556,.553,.544,.538],.51:[.517,.520,.516,.514,.513,.502,.497],1.01:[.540,.542,.537,.535,.531,.517,.507],
 2.01:[.691,.699,.691,.686,.681,.654,.629],3.01:[.971,.985,.972,.962,.948,.898,.855]}
TS=[0,10,20,25,30,40,50]; STD=[.1134,.2919,.681,1.007,1.470,2.914,5.482]
def weights(grid,x):
 if x in grid:return [(grid.index(x),1)]
 lo=max(i for i,y in enumerate(grid) if y<x);f=(x-grid[lo])/(grid[lo+1]-grid[lo]);return [(lo,1-f),(lo+1,f)]
def kw(tc,I):
   Q=list(H)
   # Equivalently interpolate a 2D grid of the conditional constants in log space.
   return math.prod((STD[j]*1e-14/H[Q[i]][j])**(w*z) for j,w in weights(TS,tc) for i,z in weights(Q,I))
def all_k(tc,m):
   T=tc+273.15; p1=3404.71/T-14.8435+.032786*T;p2=2902.39/T-6.4980+.02379*T
   base=[p1,p2]; adj=[(35.2911,.8491,-.320,.055,-1583.09,-5.4366),(38.2746,1.6057,-.647,.113,-1738.16,-6.0346)]
   ds=[b+u*math.sqrt(m)+v*m+w*m**1.5+x*m*m+y*math.sqrt(m)/T+z*math.sqrt(m)*math.log(T) for b,(u,v,w,x,y,z) in zip(base,adj)]
   return dict(K0=warm_k(tc,m),K1=10**-ds[0],K2=10**-ds[1],Kw=kw(tc,m))
def checkfile(p):
 raw=pathlib.Path(p).read_bytes();d=json.loads(raw); here=pathlib.Path(__file__).parent
 shape=json.loads((here/'ix-domain.json').read_text()); nc=0; mx=[0.]*4;gaslaws=0
 for id,expected in shape['counters'].items():
   assert (d['rows'][id]['wet'],d['rows'][id]['coldHull'],d['rows'][id]['warm'])==(expected['wet'],expected['coldHull'],expected['hdBoxDissocMeasuredSaltDomain'])
 for records in [*d['selectedFrames'].values(),d['snapshot']]:
  for s in records:
   if not s.get('warmParameterSupportOnly'):
    assert s['conditional'] is None
    continue
   m=s['saltMolal'];tc=s['TgC']; k=all_k(tc,m); P=s['Pmb'];pco=s['initialPco2Mbar'];cg=s['dryCO2Mol']; W=s['liquidKg']; b=cg*(P/pco-1)
   q=dict(waterKg=W,pressureAtm=P/1013.25,gasCO2Mol=cg,nonCO2DryMol=b,waterVaporMol=0)
   for key,law,bkg,acid in [('conditional','piston',k,0),('fixedVolume','rigid',k,0),('fixedPco2','imposed',k,0),('base1meq','piston',k,.001),('acid1meq','piston',k,-.001)]:
    o=s['conditional'] if key=='conditional' else s['controls'][key];q.update(NaOHmol=W*max(acid,0),HClmol=W*max(-acid,0));a=psolve(q,bkg,law)
    delta=[abs(a['aqMol']-o['aqMol']),abs(a['pHm']-o['pHm']),abs(a['CO2star']-o['co2starMol']),abs(a['HCO3']-o['bicarbonateMol'])]
    mx=list(map(max,mx,delta)); assert max(delta)<5e-12,(s['age'],s['site'],key,delta)
    if law=='rigid':assert abs(o['vapourPartialChangeMbar'])<1e-12;gaslaws+=1
    nc+=1
 # Soundness of support: signed excess salinity g/kg solution of native saturated ice-coexistent
 # branch over the lower experimental hull; root at derivative maximum, valid d=1..10 ONLY.
 dc=(.884-math.sqrt(.884**2-4*.01671*4.8))/(2*.01671);g=lambda z:4.8*z-.442*z*z+.00557*z**3-21.9
 assert max(map(g,[1,dc,10]))< -7.8
 # 30x from genesis; UTC floor as documented, independent datetime check.
 epoch=datetime.datetime.fromisoformat('2026-12-25T17:18:24.945+00:00');utc=epoch+datetime.timedelta(milliseconds=math.floor(d['snapshotAge']*86400000/30))
 assert d['snapshotUTC']==utc.isoformat(timespec='milliseconds').replace('+00:00','Z')
 # Internal 1935 Table II vs III: see docs for square-root ionic-strength abscissa in Table III.
 checks=[(I, H[I][3],1+math.log10(H[I][3])) for I in (.51,1.01,2.01)]
 return dict(resultsSHA256=hashlib.sha256(raw).hexdigest(),nativeSnapshotAndSelectedFrameChecks=nc,rigidVaporInvariantCases=gaslaws,
  maxAbsErrors=dict(zip(['DIc_mol','pHm','CO2star_mol','HCO3_mol'],mx)),wetDomainMatches=True,snapshotUTC=utc.isoformat(),
  mostPositiveNativeIceCurveMinusColdObservationHull_gNaClPerKgSolution=g(dc),atTemperatureC=-dc,watertable1935InternalChecks=checks)
if __name__=='__main__':
 result=checkfile(sys.argv[1]);s=json.dumps(result,indent=2,allow_nan=False);(pathlib.Path(sys.argv[2]).write_text(s+'\n') if len(sys.argv)>2 else print(s))
