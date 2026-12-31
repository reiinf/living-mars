"""Dry cap regression specific to all three contact permutations."""
from experiment import *
rows=[]
for i in [0,2,4]:
 x,state,src=opening(i);rec=chain()[2][0]
 for u in [350.01,349.999]:
  a=[v.copy()for v in state];a[2][0,i]=u;a[1][:,2]=m.h(a[2],'mineral')@x['Cdeep'];before=[v.copy()for v in a]
  try:step(a,src,x,rec,10.)
  except (ValueError,RuntimeError,ArithmeticError) as e:
   assert 'dry analogue outside' in str(e),str(e);assert all(np.array_equal(v,b)for v,b in zip(a,before));rows.append(dict(contact=i,beforeK=u,failed=str(e),inputUnchanged=True))
  else:raise AssertionError(('dry cap was not applied',i,u))
(P/'guards.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n');print(rows)
