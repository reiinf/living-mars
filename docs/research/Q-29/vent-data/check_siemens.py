import json
from pathlib import Path
src=json.loads(Path(__file__).with_name('siemens.json').read_text())
tr=src['training_coarse']['closed'];te=src['heldout_fine']['closed']
a=(tr['max_air_head_mm']-tr['pond_mm'])/tr['wetting_entry_assumed_mm']
pred_threshold=te['pond_mm']+a*te['wetting_entry_assumed_mm']
pred_fixed=tr['max_air_head_mm']
pred_pond=te['pond_mm']
pred_untrained=te['pond_mm']+te['wetting_entry_assumed_mm']
actual=te['max_air_head_mm']
res=dict(trained_a=a,heldout_actual_mm=actual,threshold_pred_mm=pred_threshold,threshold_abs_error_mm=abs(pred_threshold-actual),fixed_pred_mm=pred_fixed,fixed_abs_error_mm=abs(pred_fixed-actual),pond_only_pred_mm=pred_pond,pond_only_abs_error_mm=abs(pred_pond-actual),no_fit_pond_plus_entry_mm=pred_untrained,no_fit_abs_error_mm=abs(pred_untrained-actual))
assert res['threshold_abs_error_mm']<res['fixed_abs_error_mm']
print(json.dumps(res,indent=2,sort_keys=True))
