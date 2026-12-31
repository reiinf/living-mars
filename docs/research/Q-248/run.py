import model as x
import json,numpy as np,math
P=x.P;D=x.D
ss=x.cases();ts=x.targets(ss[0]['pore']);out=dict(cases=ss,targets=ts,mapKeys=['case','target','nsoil','r','A','B','G','heatNeed','fullHeatAvailable','margin','minUniformAccess','minFrontAccess','minBackAccess','minUniformSourceT','minInitialSourceExcess','maxReceiverFractionUniformAll','maxReceiverC'],map=[],fractionGrid=[],actualPaths=[],contactChecks=[])
for s in ss:
 for t in ts:
  for n in [0,1,3,5]:
   for r in [0.,.25,.5,.75,1.]:
    a=x.threshold(s,t,n,r,1.,'uniform')
    vals=[x.min_access(np.array(s['sourceC']),np.array(s['sourceT']),t['T'],a['need'],pol)for pol in ('uniform','front','back')]
    out['map'].append([s['name'],t['label']+':'+str(t['tag']),n,r,a['A'],a['B'],a['G'],a['need'],a['available'],a['margin'],*vals,a['minUniformSourceT'],a['minUniformInitialSourceExcess'],a['maxReceiverFraction'],a['maxReceiverC']])
    if s['name'] in ('genesis','deep-final') and t['tag']==0 and t['label'] in ('onset','full','warm280') and n in (0,5) and r in (0.,1.):
     for f in [.01,.025,.05,.1,.25,.5,.75,1.]:
      z=x.threshold(s,t,n,r,f,'uniform');out['fractionGrid'].append(dict(case=s['name'],target=t['label'],**z))
# Measured numerical historical path, not physical efficiency.
initial=ss[0];none=ss[-1];src0=sum(initial['sourceC'])*(initial['sourceT'][0]-x.TREF)
t0=next(t for t in ts if t['tag']==0 and t['label']=='onset');t1=next(t for t in ts if t['tag']==0 and t['label']=='full')
for s,depth in zip(ss[1:4],[.05952380952380952,.1388888888888889,.21825396825396826]):
 rem=float(np.array(s['sourceC'])@(np.array(s['sourceT'])-x.TREF));delivered=src0-rem
 if s['name']=='deep-final':
  rr=json.load(open(D/'Q-208/results-mineral.json'));peak=rr['maxGroundT'];# source path whole trace peak from Q214 README overall
  # all accepted phase states on source path Q188/194/202/208
  y=[];poreK=[];groundK=[]
  for fn in ['Q-188/large_hot.npz','Q-194/high.npz','Q-202/mineral.npz','Q-208/mineral.npz']:
   a=np.load(D/fn);y.extend(a['steps_y'][:,2]);poreK.extend(a['history'][:,8]);groundK.extend(a['history'][:,6])
  peakU=max(y)
 else:
  label=s['name'].split('-')[0];rr=json.load(open(D/'Q-214'/f'{label}.json'));y=np.concatenate([np.load(D/'Q-214'/f'{label}-{i:02}.npz')['y'][:,2]for i in range(4)]);peakU=float(max(y))
 out['actualPaths'].append(dict(case=s['name'],depth=depth,sourceInitialExcess=src0,sourceRemainingExcess=rem,delivered=delivered,
   endPoreU=s['pore']['U'],peakPoreU=float(peakU),endPoreGainVersusNone=s['pore']['U']-none['pore']['U'],
   endGainFractionOfDelivered=(s['pore']['U']-none['pore']['U'])/delivered,
   initialIdealOnsetFractionOfDelivered=(t0['U']-initial['pore']['U'])/delivered,
   initialIdealFullFractionOfDelivered=(t1['U']-initial['pore']['U'])/delivered,
   remainingPoreOnlyToOnset=t0['U']-s['pore']['U'],
   remainingPoreOnlyToFull=t1['U']-s['pore']['U'],
   residualSourceAtOnset=float(np.array(s['sourceC'])@(np.array(s['sourceT'])-t0['T'])),
   diffusionScale=[math.erfc(depth/(2*math.sqrt(alpha*secs))) for alpha in [3.00719e-8, .039/(1211*630)]for secs in [x.SOL,5*x.SOL,27.135455*x.SOL]]))
# Actual Q231 direct warm source finite heat and exact Q243 combined check
j=json.load(open(D/'Q-231/results.json'));z=j['warm'];b=z['initialB'];a=z['initialA'];tot=a['U']+b['U'];C=a['C']
for t in ts:
 if t['tag']==0 or t['label'] in ('supported-liquid-at-273.15','necessary-cold-bound-not-onset'):
  receiver=x.receiver_delta(t['T'],b)
  sep=t['U']+C*t['T']+b['U']+receiver-tot
  out['contactChecks'].append(dict(target=t['label'],tag=t['tag'],T=t['T'],separateDeficit=sep,receiverDelta=receiver))
q243=json.load(open(D/'Q-243/bounds.json'));out['q243']= [dict(name=r['name'],energyToFirstGlobalMelt=r['energyToFirstGlobalMelt'],T=r['fullyMixedFiniteEquilibrium']['T'])for r in q243['cases'] if r['name'] in ('overlap','mineral-1sol','none-1sol','warm-3sol')]
out['diffusionScope']='erfc fixed boundary temperature step only, not delivered energy fraction or time to melt; Q214 alpha and InSight k/rho/cp, no new hot source calibration'
out['diffusionColumns']=['Q214 1 sol','Q214 5 sol','Q214 27.135455 sol','InSight 1 sol','InSight 5 sol','InSight 27.135455 sol']
json.dump(out,open(P/'results.json','w'),separators=(',',':'),allow_nan=False)
print('map',len(out['map']),'fraction',len(out['fractionGrid']),'paths',out['actualPaths'])
