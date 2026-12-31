"""Profile actual Q108, no writes to upstream."""
import sys,cProfile,pstats,io
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Q-108'))
import experiment as x
for lev in (2,3):
 for scenario in ('contrast_source_off','contrast'):
  q,z,m,p0,*_=x.init(level=lev,scenario=scenario)
  pr=cProfile.Profile();pr.enable()
  for i in range(6):q,d=x.step(q,z,m,50.,p0=p0);q,a=x.geometry(q,z,p0)
  pr.disable();s=io.StringIO();pstats.Stats(pr,stream=s).sort_stats('cumtime').print_stats(20);print(lev,scenario,s.getvalue())
