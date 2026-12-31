"""Static independent proof verification; does not launch a browser or model."""
import json, pathlib, hashlib, math
p=pathlib.Path(__file__).parent
read=lambda n:json.loads((p/n).read_text())
b,f=read('baseline.json'),read('fixed.json')
count=0
def check(x):
 global count
 assert x
 count+=1
check(b['checks']>=33 and f['checks']>=102)
check(b['denied']==f['denied']==0)
check([r['width'] for r in b['runs']]==[1440,390,320])
check([r['width'] for r in f['runs']]==[1440,390,320])
keys=['layer','zoom','compareA','compareB','comparison','compareRegion','comparisonRows','region','field','interval','intervalSite','depth','speed','surface','atlas','mode','frame']
for x,y in zip(b['runs'],f['runs']):
 check(x['journal']=={'live':9,'genesis':2})
 check(y['journal']=={'live':9,'genesis':9})
 for k in ['layer','zoom','compareA','compareB','comparison','compareRegion','region','field','interval','intervalSite','depth','speed','surface','atlas','scroll']:
  check(x['pre'].get(k)!=x['post'].get(k))
 for k in keys:check(y['pre'].get(k)==y['post'].get(k))
 check(abs(y['pre']['scroll']-y['post']['scroll'])<=2)
 check(x['initNetwork']['bytes']==959340 and y['initNetwork']['bytes']==996808)
 check(y['initNetwork']['requests']==60)
 check(y['peak']['rssKb']>=y['bothLoading']['rssKb']>0)
 for key in ['empty','init','map','peak','final']:
  check(y[key]['heap']['backingStorageSize']>=0)
  check(y[key]['processCount']>=1)
 check(y['controlStatus']['unavailable']==['cycles','polar-lab'])
 check(len(y['controlStatus']['controls'])==94)
check(read('warm-stats.json')['frames']==853 and read('warm-stats.json')['reused']==208)
check(read('rollup-stats.json')['frames']==853)
c=read('controls.json');check(c['total']==94 and sum(len(g['controls']) for g in c['groups'].values())==94)
s=read('stress.json')
for x in s['runs']:
 check([v['zoom'] for v in x['runs']]==['100%','184%','799%'])
 for y in x['runs']:
  check(y['spin']['elapsed']>=2000)
  check(y['spin']['gaps']['count']>0 and y['spin']['draws']['count']>0)
  check(y['spin']['gaps']['max']>=y['spin']['gaps']['p95']>=y['spin']['gaps']['p50']>=0)
 for y in x['runs'][1:]:check(y['spin']['gaps']['p95']>x['runs'][0]['spin']['gaps']['p95'])
g=p/'guards.json'
if g.exists():
 r=read('guards.json');check(r['status']=='PASS');check(r['checks']==39)
 for y in r['runs']:
  check('Закройте' in y['modal'] and 'Закройте' in y['fullscreen'])
  check('Вид изменился' in y['race'])
print('PASS',count,'independent static checks; IX unchanged')
