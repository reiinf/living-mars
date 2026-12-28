"""Contract Q16's SHA-locked Q15 ledger to just the 2 local atmospheric boundary series."""
import gzip,json,hashlib,sys
buf=gzip.open(sys.argv[1],'rb').read()
digest=hashlib.sha256(buf).hexdigest()
assert digest=='2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46'
a=json.loads(buf);q=a['openingLastYear']['q'];non=sum(q[k] for k in q if k!='co2');G=3.71;SIG=5.670374419e-8
fields=['TsRef','mRef','pCO2End','H','lowerAirEnd','incoming','LWdown','swSurfaceRef','mOpen','heightPressureOpen','pCO2Open']
b=[]
for i in [6,7]:
 st=a['bands'][i]; ds=[d['bands'][i] for d in a['daily']]
 # Q15 surface eps is gray and uniform across the source's physical spectral bins;
 # downwelling does not depend on surface T. Sum(B)=sigma*T^4.
 rows=[]
 for t in ds:
  fr=t['m0']/(1+t['m0']);eps=.96*(1-fr)+.87*fr
  down=t['lw'][0]/eps+SIG*t['ground'][0]**4
  assert down>=0 and t['heat']==t['waterLatent']==0
  rows.append([t['ground'][0],t['m1'],t['pc1local'],t['H'],t['air'][0],t['incoming'],down,t['sw'][0],t['m0'],t['P0local'],t['pc0local']])
 b.append(dict(meta=st,openingGround=ds[0]['oGround'],openingMass=ds[0]['m0'],rows=rows))
 # Flux masses elsewhere use all 34 original belts, no invented reservoir per local area.
outside=lambda t:sum(t[i]*a['bands'][i]['w'] for i in range(36) if i not in (6,7))
r={'ledgerRawSha':digest,'sourceSeriesSha':a['sourceSeriesSHA'],'openingSHA':a['openingLastYearSHA'],'fieldKeys':fields,'nDays':687,'daySeconds':86400,'nonCO2mbar':non,'gas0KgGlobalM2':q['co2']*100/G,'otherIce0KgGlobalM2':outside([s['m'] for s in a['openingLastYear']['ground']]),'ls':[d['ls'] for d in a['daily']],'gasRefKgGlobalM2':[(d['dryP']-non)*100/G for d in a['daily']],'otherIceKgGlobalM2':[outside([s['m1'] for s in d['bands']]) for d in a['daily']],'bands':b}
raw=(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n').encode()
open(sys.argv[2],'wb').write(gzip.compress(raw,mtime=0))
print(hashlib.sha256(raw).hexdigest(),len(raw))
