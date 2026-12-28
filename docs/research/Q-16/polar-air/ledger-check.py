#!/usr/bin/env python3
"""Independent exact-Q15 replay cross-check; optional carbon-generated ledger."""
from pathlib import Path
import math,json,gzip,hashlib,os
p=Path(os.environ.get('Q16_LEDGER',Path(__file__).parent/'../mars-q16-carbon/local-ledger.json.gz'))
raw=gzip.decompress(p.read_bytes());sha=hashlib.sha256(raw).hexdigest()
if sha!='2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46':raise ValueError('not exact Q16 carbon replay ledger')
x=json.loads(raw)
A=4*math.pi*3389500**2;factor=A*86400/590000/1e15
h={k:{'bandDays':0,'areaDays':0,'sumH':0,'sumPostPressureProxyH':0,'maxIncomingSW':0,'netDepositionE15kg':0,'grossDepositionE15kg':0,'grossSublimationE15kg':0,'maxSensRecalcErrorWm2':0}for k in ('N','S')}
for d in x['daily']:
 decl=math.degrees(math.asin(math.sin(math.radians(25.2))*math.sin(math.radians(d['ls']))))
 for b,z in zip(x['bands'],d['bands']):
  if not (z['m1']>1e-6 and all(q*decl<0 and abs(q)>90-abs(decl) for q in (b['lo'],b['hi']))):continue
  t=h['N' if b['lat']>0 else 'S'];w=b['w'];s=-z['sensible']
  t['bandDays']+=1;t['areaDays']+=w;t['sumH']+=w*s
  t['sumPostPressureProxyH']+=w*.09*z['P1local']/6.36*(z['air'][0]-z['ground'][0])
  t['netDepositionE15kg']+=w*z['dm']*A/1e15
  t['grossDepositionE15kg']+=w*max(z['dm'],0)*A/1e15
  t['grossSublimationE15kg']+=w*max(-z['dm'],0)*A/1e15
  t['maxIncomingSW']=max(t['maxIncomingSW'],z['incoming'])
  t['maxSensRecalcErrorWm2']=max(t['maxSensRecalcErrorWm2'],abs(s-z['H']*(z['air'][0]-z['ground'][0])))
for t in h.values():
 t['meanExactHGroundWm2']=t.pop('sumH')/t['areaDays']
 t['meanPostPressureProxyHGroundWm2']=t.pop('sumPostPressureProxyH')/t['areaDays']
 t['disableHFixedEnergyEquivalentLessIceE15kg']=-t['meanExactHGroundWm2']*t['areaDays']*factor
print(json.dumps({'sourceLedgerUncompressedSHA256':sha,'sourceSeriesSHA256':x['sourceSeriesSHA'],'hemisphere':h,'scope':'Same Q15 frozen complete geometrically dark bands with closing positive ice. Exact opening P coefficient verified. Energy equivalent is not simulated mass.'},indent=2))
