#!/usr/bin/env python3
"""Independent source comparison; no canonical changes. standard library."""
import json, math, statistics as stats
from pathlib import Path
src=json.loads(Path(__file__).with_name('observations.json').read_text())
rows=src['rows']
def frac(row):return row[2]/100, 1-row[3]/100
def fit(train):
    # least squares in log k/k0 versus log remaining pore-volume fraction
    xx=[math.log1p(-frac(r)[0]) for r in train]
    yy=[math.log(frac(r)[1]) for r in train]
    return sum(x*y for x,y in zip(xx,yy))/sum(x*x for x in xx)
def eval_(test,predict):
    errors=[100*abs(predict(frac(r)[0])-frac(r)[1]) for r in test]
    return {'MAE_pp':sum(errors)/len(errors),'max_pp':max(errors)}
train=[r for r in rows if r[1]<=20]
test=[r for r in rows if r[1]>20]
p=fit(train)
preds={'parallel':lambda f:1-f,'coating':lambda f:(1-f)**2,'neck_1pct':lambda f:max(0,1-f/.01)**2,'fit_low_saturation':lambda f:(1-f)**p}
comparison={k:{'train':eval_(train,v),'heldout':eval_(test,v),'all':eval_(rows,v)} for k,v in preds.items()}
# closest independent specimen pair with >=5 percentage point observed k difference
pairs=[(abs(a[2]-b[2]),abs(a[3]-b[3]),a,b) for i,a in enumerate(rows) for b in rows[i+1:] if abs(a[3]-b[3])>=5]
delta_f,delta_k,a,b=min(pairs,key=lambda q:q[0])
frozen=src['frozen_sand']
f_ice=1-frozen['liquid_saturation_min_connected']
out={'training_ids':[r[0] for r in train],'heldout_ids':[r[0] for r in test],'fit_exponent':p,'model_error':comparison,'nearest_pair_with_k_loss_difference_ge_5pp':{'a':a,'b':b,'delta_porosity_loss_pp':delta_f,'delta_permeability_loss_pp':delta_k},'all_measured_positive':all(frac(r)[1]>0 for r in rows),'all_coating_overpredict':all(preds['coating'](frac(r)[0])>frac(r)[1] for r in rows),'neck_1pct_false_zero_count':sum(preds['neck_1pct'](frac(r)[0])==0 and frac(r)[1]>0 for r in rows),'frozen_sand_conditional_volume':{'nonliquid_pore_fraction':f_ice,'fixed_neck_predicts_zero':preds['neck_1pct'](f_ice)==0,'measured_ct_connection_at_liquid_saturation':frozen['liquid_saturation_min_connected'],'note':'geometry observation, not exact bulk k at this specific saturation'}}
assert out['neck_1pct_false_zero_count']==12
assert out['all_coating_overpredict']
assert comparison['fit_low_saturation']['heldout']['MAE_pp']>10
print(json.dumps(out,indent=2))
