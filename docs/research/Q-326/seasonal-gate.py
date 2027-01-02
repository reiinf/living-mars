"""One previously specified observation screen of existing Q70/Q75. No climate integrations or fitted parameters."""
import hashlib,json, pathlib,sys,numpy as np
R=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else pathlib.Path.cwd());D=R/'docs/research';out=pathlib.Path(__file__).parent
sha=lambda x:hashlib.sha256(x).hexdigest(); protocol=sha((out/'SEASONAL-GATE.md').read_bytes()); assert protocol=='67ed78558863e3b7da182b00af878876623df45288cae580a32e242b6b27bf1c';H={}
def file(p,pin=None):
 b=p.read_bytes();h=sha(b);H[str(p.relative_to(R))]=h
 if pin: assert h==pin,(p,h,pin)
 return b
raw=file(D/'Q-10/carbon/vl_avep.dat','6307b96c1a211b36b5d9001a5efeeb1b6ab4407e06f95aa18d667c38c52acd30').decode();obs=[s.split() for s in raw.splitlines()];obs=[r for r in obs if r[0]=='VL2' and int(r[1])==1 and r[16]=='BB' and 0<=float(r[15])<=.001 and float(r[4])>0];assert len(obs)==360
bins=[];ob=[];ns=[]
for k in range(36):
 o=[float(r[4]) for r in obs if int(float(r[2])//10)==k]
 if len(o)>=3: bins.append(k);ob.append(float(np.median(o)));ns.append(len(o))
ob=np.array(ob);kg=np.array(bins)*10+5; support=len(bins)>=15 and int(np.argmin(ob)) not in (0,len(bins)-1)
if not support: print(json.dumps({'status':'insufficient data','bins':bins}));sys.exit()
ob=ob/ob.mean()
def inputSeries(q):
 if q==70:
  p=D/'Q-70/nominal-series.npz';file(p);data=np.load(p,allow_pickle=False);return data['Ls'],data['globalPressurePa']
 manifest=D/'Q-75/nominal-series-manifest.json';m=json.loads(file(manifest));ls=[];pressure=[]
 for c in m['chunks']:
  p=D/'Q-75'/c['name'];file(p,c['sha']);d=np.load(p,allow_pickle=False);ls.append(d['Ls']);pressure.append(d['globalPressurePa'])
 ls=np.concatenate(ls);pressure=np.concatenate(pressure); assert sha(ls.tobytes())==m['arrays']['Ls']['sha'] and sha(pressure.tobytes())==m['arrays']['globalPressurePa']['sha'];return ls,pressure
rmse0=float(np.sqrt(np.mean((ob-1)**2)));scores={}
for label,q in [('Q70 nominal',70),('Q75 A kappa=1e7',75)]:
 ls,p=inputSeries(q);assert p.shape==ls.shape and len(p)==1374
 a=np.array([np.median(p[(ls//10)==k]) for k in bins]);a=a/a.mean();rmse=float(np.sqrt(np.mean((a-ob)**2)));corr=float(np.corrcoef(a,ob)[0,1]);dPhase=int(abs((kg[np.argmin(a)]-kg[np.argmin(ob)]+180)%360-180));gap=float(abs(np.ptp(a)-np.ptp(ob))); rules={'lowerRmseThanConstant':rmse<rmse0,'corrAtLeast0p85':corr>=.85,'minWithin15deg':dPhase<=15,'rangeErrorAtMost6pp':gap<=.06,'resolvedMinimumInterior':int(np.argmin(a)) not in (0,len(a)-1)};scores[label]={'normalizedRMSE':rmse,'correlation':corr,'minimumLsBinCenter':int(kg[np.argmin(a)]),'deltaMinimumDegrees':dPhase,'relativeRangePcnt':100*float(np.ptp(a)),'rangeErrorPp':100*gap,'rmseReductionPcnt':100*(1-rmse/rmse0),'criteria':rules,'passPressureProxyOnly':all(rules.values())}
res={'protocolSHA256':protocol,'oneShotMultiobservableDecision':'Pressure proxy only; no GO to replace canonical physics, and no claim that station pressure equals global mass. Screen ends here.','station':'Viking 2','missionYear':1,'positiveQualityBBSols':len(obs),'binsCenterLs':kg.tolist(),'counts':ns,'observedRelativeRangePcnt':100*float(np.ptp(ob)),'observedMinimumLsBinCenter':int(kg[np.argmin(ob)]),'constantBaselineNormalizedRMSE':rmse0,'scores':scores,'inputSHA256':H};print(json.dumps(res,indent=2,allow_nan=False))
