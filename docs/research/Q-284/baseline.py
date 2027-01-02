"""Small independent arithmetic/pin audit of Jan 1 research outputs.
Not a repeat of the full physics solver; never treats report assertions as measured rates.
"""
import gzip, json, math, hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
research=here.parent
get=lambda q,f: json.loads((gzip.open(research/q/f,'rt') if f.endswith('.gz') else open(research/q/f)).read())
checks=0
def check(ok,reason):
 global checks
 if not ok: raise AssertionError(reason)
 checks+=1
def near(a,b,abs_tol=1e-12,rtol=1e-12):
 return math.isclose(a,b,rel_tol=rtol,abs_tol=abs_tol)
a=get('Q-273','results.json.gz')
f=get('Q-273','front-results.json')
MFe=55.845; MO=15.999; MFeO=MFe+MO; MFe2O3=2*MFe+3*MO
capacity={}
for r in a['table']:
 v=r['w']*(1-r['f3'])*(MO/2)/((1-r['f3'])*MFeO+r['f3']*MFe2O3/2)
 # Published script uses rounded molar masses as stated constants; tolerance <2e-6.
 check(near(r['c'],v,abs_tol=3e-7),'Fe stoichiometric capacity')
 capacity[r['name']]=r['c']
 check(near(r['depth178mm']*1e-3*1500*r['c'],a['target']),'depth at day178')
 check(near(r['depthIXmm']*1e-3*1500*r['c'],a['capIX']),'depth at nominal cap')
nmatch=0
for r in a['scenarios']:
 C=capacity[r['name']]*r['rho']*r['z']*r['a']
 check(near(C,r['C']),'finite solid capacity')
 for day in (178,1000):
  bound=min(C,a['m0']*(1-(1-r['r'])**day))
  check(near(r['remain'+str(day)],a['m0']-bound),'analytic finite reserve')
 if r['r']==.015 and C>=a['target']:
  nmatch+=1
check(a['match178']==nmatch,'capacity scenario count')
for r in f['rows']:
 check(near(r['bound']+r['remaining'],f['m0']),'finite front mass')
 check(0<=r['depth']<=r['depthLimit']+1e-12,'front depth')
 check(near(r['bound'],r['f']*f['S']*r['depth']),'front capacity')
check(near(f['requiredD']['1'],f['target']**2/(2*f['S']*f['prescribedDose'])),'prescribed inverse')
oxygen_checks=checks
# Q274: independent metadata and layout coverage arithmetic; not raw rows (not versioned).
roll=get('Q-274','results.json.gz')
for d in roll['editions']:
 T=d['transport'];B=T['base'];gs=T['groups']; demo=d['demo']; projection=d['projection']
 check(B['rawBytes']<=16_000_000,'base limit')
 check(sum(p['bytes'] for p in B['parts'])==B['bytes'],'base parts sizing')
 check(T['totalBytes']==B['bytes']+sum(g['bytes'] for g in gs)==demo['bytes'],'transport sizing')
 check(T['fullRows']==demo['rows']==projection['rows'],'total rows')
 check(T['fullRows']==B['frameCount']+sum(z['frameCount'] for g in gs for z in g['fragments']),'row counts')
 check(T['fullNodes']==B['nodeCount']+sum(z['nodeCount'] for g in gs for z in g['fragments']),'node counts')
 for now in range(T['start']-3600000,T['end']+3600001,60000):
  target=min(T['end'],max(T['start'],now))
  last=gs[-1]['lastSlot'];slot=max(0,min(last,(now-T['start'])//T['slotMs']))
  group=next(g for g in gs if g['lastSlot']>=min(last,slot+1))
  check(group['endUtcMs']>=target,'dynamic past preload coverage')
overlap=roll['overlap']
check(overlap['common']==overlap['commonDaily']+overlap['commonMinute'],'row partition')
check(overlap['common']+overlap['agedOut']==overlap['earlier'],'prior retained or aged out')
check(overlap['common']+overlap['newRows']==overlap['later'],'current retained or new')
roll_checks=checks-oxygen_checks
# Q278: independently check all archived file hashes and exact sum of pressure/mass route per sol.
polar='Q-278'; manifest=get(polar,'manifest.json')
for file,sha in manifest.items():
 check(hashlib.sha256((research/polar/file).read_bytes()).hexdigest()==sha,'actual archived SHA '+file)
pc=get(polar,'pressure-cause.json'); s=get(polar,'summary.json')
for sol in pc['perSol']:
 check(near(sol['endPressurePa']-sol['startPressurePa'],sol['globalPaChange']),'pressure delta')
 check(near(sum(sol['pathsPressurePa']),sol['globalPaChange'],abs_tol=1e-10),'pressure route')
 check(sol['globalPaChange']>0,'positive per-sol pressure delta')
 for phase in ('Start','End'):
  total=sum(sol[k+phase+'Kg'] for k in ('gas','solidAir','ground'))
  check(near(total,sol['carbon'+phase+'Kg'],abs_tol=5,rtol=1e-14),'finite carbon mass')
check(near(sum(x['globalPaChange'] for x in pc['perSol']),s['finalPressure']-s['initialPressure']),'total seasonal pressure')
check(near(pc['currentGlobalPaPerSol'],(s['finalPressure']-s['initialPressure'])/22),'mean seasonal pressure rate')
polar_checks=checks-oxygen_checks-roll_checks
output={'checks':checks,'oxygenChecks':oxygen_checks,'capacityScenarioMatches':nmatch,'rolloverChecks':roll_checks,'polarChecks':polar_checks,'polarActualHashes':len(manifest),'status':'PASS','scope':'independent report arithmetic and actual archive pins; not full solver, raw Q274 frames omitted from Git'}
here.joinpath('baseline-results.json').write_text(json.dumps(output,indent=2)+'\n')
print(json.dumps(output,indent=2))
