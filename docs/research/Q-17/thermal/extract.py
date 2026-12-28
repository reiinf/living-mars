"""Extract predeclared eight isolated column initial states from the exact Q15 ledger."""
import json,gzip,sys,hashlib
raw=gzip.open(sys.argv[1],'rb').read()
s=hashlib.sha256(raw).hexdigest()
assert s=='2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46'
r=json.loads(raw); out=[]
for i,b in enumerate(r['bands']):
 if b['lat'] not in (-52.5,-57.5):continue
 for L in (30,90,150,210):
  j=min(range(len(r['daily'])),key=lambda j: abs((r['daily'][j]['ls']-L+180)%360-180))
  day=r['daily'][j];v=day['bands'][i]
  out.append(dict(lat=b['lat'],latBounds=[b['lo'],b['hi']],LsTarget=L,Ls=day['ls'],day=day['day'],openingSoil=v['oGround'],closingSoil=v['ground'],m0=v['m0'],m1=v['m1'],netLWsurface=v['lw'][0],solarAbsorbed=v['sw'][0],insolation=v['incoming'],lowerK=v['air'][0],H=v['H'],pcOpening=v['pc0local'],pcClosing=v['pc1local']))
print(json.dumps(dict(sourceSeriesSHA=r['sourceSeriesSHA'],sourceLedgerSHA=s,cases=out),indent=2))
