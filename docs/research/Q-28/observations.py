"""Small numeric transcriptions only, not copies of papers or datasets."""
import json, math
# Wang et al. 1998 Table 2, mean water inflow mm/min, same sand, heads cm.
heads=[-10,-5,0,3,5,10]
open_rate=[8,9,19,20,20,20]
confined=[2,3.5,4,5,2,2]
# first 4 are training, last two held out; least-squares rate multiplier
c=sum(x*y for x,y in zip(open_rate[:4],confined[:4]))/sum(x*x for x in open_rate[:4])
pred=[c*x for x in open_rate[4:]]
rmse=lambda p,y: math.sqrt(sum((a-b)**2 for a,b in zip(p,y))/len(y))
# Chen 2019 section 3: peak cumulative inlet volume, relative air pressure.
# Not necessarily retained liquid; ideal-gas fraction is conditional, not observed.
rows=[]
for n,vent,Q,P in [(1,180,392.04,0),(2,120,366.52,26.03),(3,60,319.08,28.01),(5,120,344.58,24.33)]:
    p0=101.3; V0=406.6
    rows.append(dict(experiment=n,far_vent_cm=vent,inlet_cm3=Q,peak_gauge_kPa=P,
         sealed_if_all_inlet_retained_abs_kPa=p0*V0/(V0-Q),
         remaining_gas_fraction_if_all_inlet_retained=(p0+P)*(V0-Q)/(p0*V0)))
print(json.dumps(dict(wang=dict(head_cm=heads,vented_rate_mm_min=open_rate,confined_rate_mm_min=confined,
    train=heads[:4],holdout=heads[4:],train_multiplier=c,heldout_predictions=pred,
    heldout_rmse=rmse(pred,confined[4:]),no_air_rmse=rmse(open_rate[4:],confined[4:]),
    observation_ratios=[o/a for o,a in zip(open_rate,confined)]),
    chen=dict(initial_gas_cm3=406.6,ambient_kPa=101.3,rows=rows)),indent=2))
