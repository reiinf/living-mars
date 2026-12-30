"""Generate concise machine-readable independent gate summary from actual logs."""
import json
from pathlib import Path
root=Path(__file__).parent
def read(n):
 return [json.loads(l) for l in (root/n).read_text().splitlines() if l.strip()]
def stand(fname):
 a=read(fname);r=a[-1];b=r['pool0'];tol=max(1e-10*b['energy'],1e-8*b['available'])
 return dict(file=fname,cells=r['cells'],sols=r['sols'],wind_RMS=r['wind_rms'],wind_J=r['wind_J_relative'],abs_J=r['abs_J_relative'],density_RMS=r['density_rms'],temperature_RMS=r['T_rms'],A_relative=r['A_relative'],energy_relative=r['energy_relative'],mass_relative=r['mass_relative'],CPU_seconds=r['cpu_s'],tracer_inventory_relative=r['audit']['tracer_error'],tracer_variance_ratio=r['audit'].get('tracer_variance_ratio'),max_tracer_ratio_change=r['audit'].get('max_tracer_ratio_change'),local_J_error=r['audit'].get('local_J2'),core_sha256=r.get('core_sha256'),gates=dict(mass=max(abs(x['mass_relative']) for x in a)<=1e-10,energy=max(abs(x['energy_relative']) for x in a)<=1e-10,absolute_J=max(abs(x['abs_J_relative']) for x in a)<=1e-10,wind_J=abs(r['wind_J_relative'])<=.01,wind_RMS=r['wind_rms']<=.5,density_RMS=r['density_rms']<=.01,entropy_checkpoints=max(x['A_delta_J'] for x in a)<=tol and min(x['S_delta_J_K'] for x in a)>=-tol/210,full_30sol=r['sols']>=30))
def main():
 rows=[stand(n) for n in ('q37-default-320-30sol.jsonl','q37-axial-320-30sol.jsonl','q39-steady-320-30sol.jsonl','q39-steady-1280-3sol.jsonl','q39-steady-1280-10sol.jsonl')]
 stress=read('entropy-stress-explicit.jsonl');bad=[dict(cells=r['cells'],case_id=x['case_id'],deltaS_J_per_kgK=x['entropy_delta_J_per_kgK'],A_delta_over_E0=x['A_delta_over_E0']) for r in stress for x in r['runs'] if x['beta']==0. and x['entropy_delta_J_per_kgK']<0.]
 out=dict(stands=rows,nonsteady_entropy_counterexamples=bad,all_1280_30sol_completed=False,live_integration='NO-GO')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
