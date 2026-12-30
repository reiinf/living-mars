import json, statistics
from pathlib import Path
src=json.loads(Path(__file__).with_name("observations.json").read_text())
rows=[dict(zip(src["conway"]["columns"], r)) for r in src["conway"]["rows"]]
out={}
for m in ("fine","medium","rock"):
    speeds={c:[r["front_speed_m_s"] for r in rows if r["condition"]==c and r["material"]==m] for c in ("cold_lowp","warm_lowp","warm_ambient")}
    means={k:statistics.mean(v) for k,v in speeds.items()}
    out[m]={"speed_m_s":means,"cold_to_warm_lowp":means["cold_lowp"]/means["warm_lowp"],"warm_lowp_to_warm_ambient":means["warm_lowp"]/means["warm_ambient"],"cold_repeats_faster_than_warm_lowp":sum(s>means["warm_lowp"] for s in speeds["cold_lowp"])}
mod=src["conway"]["model_table3"]
times=[h/q for h,q in zip(mod["total_heat_J_m2"],mod["heat_flux_W_m2"])]
t=src["baker"]["table1_progress_report"]["calculated_signed_percent_expulsion"]
res={"flow_speed_controls":out,"fine_direction_train_heldout_medium_rock":[out[k]["cold_to_warm_lowp"]>1 for k in ("medium","rock")],"author_model_freezing_time_recomputed_s":times,"baker_subset_signed_percent_median":statistics.median(x for r in t for x in r),"baker_subset_interval_median":[statistics.median(c) for c in zip(*t)],"baker_subset_negative_count":sum(x<0 for r in t for x in r),"baker_subset_count":sum(map(len,t))}
assert all(t>0 for t in times)
print(json.dumps(res,indent=2))
