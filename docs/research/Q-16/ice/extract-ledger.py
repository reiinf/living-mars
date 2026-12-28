"""Diagnostic frozen Q15 replay summary, no simulation or repair."""
import gzip,json,hashlib,sys,statistics
expected='2f8cb7688b69e85943b0b43e0aa532673969bc21de4731e970165ae2e326dc46'
raw=gzip.open(sys.argv[1],'rb').read()
if hashlib.sha256(raw).hexdigest()!=expected:raise ValueError('wrong Q15 replay')
j=json.loads(raw);assert j['sourceSeriesSHA']=='3487edbb3cb79a45beabb4d70c19ca62adefeb16d7a908dde56989ea361b17a0'
data={}
for index in [-1,0]:
 lat=j['bands'][index]['lat'];rows=[(r['ls'],r['bands'][index]) for r in j['daily']]
 cond=[(l,x) for l,x in rows if x['dm']>0]
 lspeak,p=max(rows,key=lambda a:-a[1]['conduction'])
 at180=min(rows,key=lambda a:abs(a[0]-180))
 data[str(lat)]={'maxUpwardW':-p['conduction'],'maxUpwardLs':lspeak,'near180':{'ls':at180[0],'upwardW':-at180[1]['conduction']},'condensingDays':len(cond),'condensingMeanUpwardW':statistics.mean(-x['conduction'] for l,x in cond),'condensingIntegralLatentEquivalentKgM2':sum(-x['conduction']*86400/590000 for l,x in cond)}
print(json.dumps({'sourceReplayUncompressedSHA':expected,'sourceSeriesSHA':j['sourceSeriesSHA'],'calendarDays':len(j['daily']),'data':data},indent=2))
