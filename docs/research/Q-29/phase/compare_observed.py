"""Numerical comparison of published summary values; no parameter fit."""
import json
from pathlib import Path
r=json.loads((Path(__file__).parent/'observations.json').read_text())
s=r['salt_crust_gas_2020']; k0=s['sand_dry_m2']; L=s['sand_sample_height_mm']
result={'crust_intrinsic_ratio_vs_dry_sand':{s0:k/k0 for s0,k in s['dry_crust_m2'].items()},
        'wet_to_dry_crust_ratio':{s0:k/s['dry_crust_m2'][s0] for s0,k in s['wet_crust_m2'].items() if k is not None},
        'illustrative_stack_conductance_relative_to_uncapped_dry_sand':{}}
# Equal cross section gas resistance in series, assuming 80mm dry sand plus crust.
# Mean k combined with individual reported thickness: NOT a measured stack.
for salt,ls in s['crust_mean_thickness_mm'].items():
    for key in ('dry_crust_m2','wet_crust_m2'):
        k=s[key].get(salt)
        if k is not None:
            result['illustrative_stack_conductance_relative_to_uncapped_dry_sand'][salt+'_'+key]=[
                1/(1+(l/L)*k0/k) for l in ls]
i=r['imamura_2022_preprint']
result['mgcl2_pore_fraction_remaining']=i['after_gt_10_cycles_porosity_approx']/i['initial_porosity_approx']
f=r['watanabe_2013']
result['frozen_breakthrough_ratio_high_to_low']=f['breakthrough_hour'][-1]/f['breakthrough_hour'][0]
print(json.dumps(result,indent=2))
