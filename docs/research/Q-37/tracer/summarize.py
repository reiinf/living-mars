"""Summarize only completed lines; `complete` requires all 29 controls."""
import json
from pathlib import Path
rows=[json.loads(line) for line in Path('results.jsonl').read_text().splitlines()]
keys=[k for k in rows[0]['ledger'] if k!='steps']
comparison=[]
for r in rows:
    a,b=r['initial'],r['final']
    comparison.append(dict(cells=r['cells'],kind=r['kind'],sign=r['sign'],seconds=r['seconds'],shift_lon_deg=b['centroid_lon_deg']-a['centroid_lon_deg'],initial_cloud_ice_kg=a['cloud_ice_kg'],final_cloud_ice_kg=b['cloud_ice_kg'],initial_cloud_fraction=a['cloud_fraction'],final_cloud_fraction=b['cloud_fraction'],water_rms_retained=b['water_rms_variation']/a['water_rms_variation'] if a['water_rms_variation'] else None,diagnostic_latent_change_J=b['diagnostic_latent_J']-a['diagnostic_latent_J']))
print(json.dumps(dict(complete=len(rows)==29,cases=len(rows),steps=sum(r['ledger']['steps'] for r in rows),max_ledger={k:max(r['ledger'][k] for r in rows) for k in keys},max_core_mass_relative=max(abs(r['dynamics']['mass_relative']) for r in rows),max_core_energy_relative=max(abs(r['dynamics']['energy_relative_residual']) for r in rows),comparison=comparison),indent=2))
