#!/usr/bin/env python3
"""Compact derived polar forcing from the exact published Q15 replay ledger.
No new physical state; no full 36-band ledger duplication.
"""
import json,gzip,sys,hashlib
raw=gzip.open(sys.argv[1],'rb').read()
s=hashlib.sha256(raw).hexdigest();assert s=='2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46',s
r=json.loads(raw);assert r['sourceSeriesSHA']=='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0'
assert len(r['daily'])==687
def rd(x):return round(x,7)
b=[]
for i,x in enumerate(r['bands']):
 if abs(x['lat'])<50:continue
 a=[d['bands'][i] for d in r['daily']]
 b.append({'lo':x['lo'],'hi':x['hi'],'lat':x['lat'],'weight':x['w'],'C':x['groundC'],'K':x['groundK'],'initialGroundK':a[0]['oGround'],'initialM':a[0]['m0'],'finalGroundK':a[-1]['ground'],'rows':[[rd(v['ground'][0]),rd(v['m1']),rd(v['dGround']),rd(v['incoming']),rd(v['dm']),rd(v['dIce']),rd(v['phaseSensibleSurface'])] for v in a]})
out={'method':'Exact Q15 last-year replay local ledger; polar bands |latitude|≥50 only, rounded 1e-7; no phase/pressure recalculation. 687 daily steps (86400s).','ledgerRawSHA':s,'sourceSeriesSHA':r['sourceSeriesSHA'],'openingSHA':r['openingLastYearSHA'],'dtSeconds':86400,'columns':['groundK','mCO2kgM2','dGroundWm2','incomingSW','dmCO2kgM2','dIceWm2','phaseSensibleSurfaceWm2'],'Ls':[rd(d['ls']) for d in r['daily']],'bands':b}
print(json.dumps(out,separators=(',',':')))
