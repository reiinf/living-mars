import sys,json,subprocess
from pathlib import Path
p=Path(__file__).parent
rows=[]
for n in [12,16,20]:
 v=json.loads(subprocess.check_output([sys.executable,str(p/'extract.py'),sys.argv[1],'--min-bins',str(n)]))
 rows.append(dict(min_bins=n,matched_sols=sum(t['test_sols'] for t in v['pressure_tests']),matched_bins=sum(t['test_bins'] for t in v['pressure_tests']),pressure=v['pooled_pressure'],wind=v['pooled_wind']))
print(json.dumps(rows,indent=2))
