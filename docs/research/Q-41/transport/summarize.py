"""Generate machine-readable convergence, lifetime, invariant and cost report."""
import json,math
from pathlib import Path
root=Path(__file__).parent
def read(n):
 p=root/n
 return [json.loads(l) for l in p.read_text().splitlines() if l.strip()] if p.exists() else []
def screen():
 data=[read(f'screen-{n}.jsonl') for n in (80,320,1280)];data=[a[-1] for a in data if a]
 rows=[]
 for a in data:
  for meth,rs in a['transport'].items():
   rows.append(dict(cells=a['cells'],method=meth,sols=a['sols'],lat_L1=rs['lat']['L1'],lat_L2=rs['lat']['L2'],lat_variance=rs['lat']['variance_ratio'],smooth_L1=rs['smooth']['L1'],smooth_L2=rs['smooth']['L2'],front_L1=rs['front']['L1'],multi_total_water_L1=rs['multi']['total_water_L1'],uniform_error=rs['uniform']['max_error'],lat_callback_cpu=rs['lat']['callback_cpu_s'],steps=a['steps']))
 orders=[]
 for m in ('donor','fct','center'):
  a=[r for r in rows if r['method']==m]
  for x,y in zip(a,a[1:]):
   orders.append(dict(method=m,from_cells=x['cells'],to_cells=y['cells'],**{k:math.log(x[k]/y[k],2) for k in ('lat_L1','smooth_L1','front_L1','multi_total_water_L1')}))
 return rows,orders
def long():
 rows=[]
 for name,want in [('long-320-30sol.jsonl',30),('long-1280-10sol.jsonl',10)]:
  a=read(name)
  if not a:continue
  r=a[-1];d=r['transport']['donor']['lat']
  for m,t in r['transport'].items():
   x=t['lat'];rows.append(dict(file=name,cells=r['cells'],sols=r['sols'],target_sols=want,completed=r['sols']==want,method=m,variance_ratio=x['variance_ratio'],L1=x['L1'],L2=x['L2'],max_error=x['max_error'],relative_variance_to_donor=x['variance_ratio']/d['variance_ratio'],L1_improvement=d['L1']/x['L1'],callback_cpu_s=x['callback_cpu_s'],callback_cpu_per_step=x['callback_cpu_s']/r['steps'],cpu_relative_to_donor=x['callback_cpu_s']/d['callback_cpu_s'],same_dry_wind_RMS=r['wind_RMS'],total_cpu_s=r['cpu_s'],limited_fraction=x['limited_fraction_mean'],pass_target=r['sols']==want and x['variance_ratio']/d['variance_ratio']>=2 and x['L1']<d['L1']))
 return rows
def invariants():
 keys=('mass_residual','partition_residual','lower_bound_error','upper_bound_error','inventory_relative_residual','global_bound_error')
 maxima={k:0. for k in keys};min_inventory=float('inf');count=0
 files=['screen-80.jsonl','screen-320.jsonl','screen-1280.jsonl','long-320-30sol.jsonl','long-1280-10sol.jsonl','retrograde-320-3sol.jsonl','zero-pools-80.jsonl']
 for n in files:
  for r in read(n):
   for meth,rr in r['transport'].items():
    for case,x in rr.items():
     count+=1
     for k in keys:maxima[k]=max(maxima[k],x[k])
     min_inventory=min(min_inventory,x['min_inventory'])
 return dict(records=count,maxima=maxima,min_inventory=min_inventory,pass_invariants=max(maxima.values())<=1e-10 and min_inventory>=0)
def extra_cases():
 out=[]
 for file in ('retrograde-320-3sol.jsonl','zero-pools-80.jsonl'):
  a=read(file)
  if not a:continue
  r=a[-1]
  for method,rr in r['transport'].items():
   for case,x in rr.items():
    out.append(dict(file=file,cells=r['cells'],sols=r['sols'],U=r['U'],method=method,case=case,**{k:x[k] for k in ('L1','max_error','variance_ratio','total_water_L1','total_water_inventory_error','min_ratio','max_ratio','min_inventory','inventory_relative_residual','global_bound_error') if k in x}))
 return out
def matched_ten():
 a=read('long-320-30sol.jsonl');b=read('long-1280-10sol.jsonl')
 a=next((x for x in a if x['sols']==10),None);b=next((x for x in b if x['sols']==10),None)
 if not a or not b:return []
 rows=[]
 for m in a['transport']:
  x=a['transport'][m]['lat'];y=b['transport'][m]['lat']
  rows.append(dict(method=m,coarse_variance=x['variance_ratio'],fine_variance=y['variance_ratio'],coarse_L1=x['L1'],fine_L1=y['L1'],observed_order=math.log2(x['L1']/y['L1'])))
 return rows
if __name__=='__main__':
 rows,orders=screen(); print(json.dumps(dict(screen=rows,empirical_refinement_orders=orders,long=long(),matched_ten=matched_ten(),additional=extra_cases(),invariants=invariants(),scope='passive synthetic dry-core research only'),indent=2))
