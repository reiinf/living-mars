from pathlib import Path
import sys, importlib.util, cProfile,pstats,io,json,time
P=Path(__file__).resolve().parent;D=P.parent
sys.path.insert(0,str(D/'Q-114'))
import experiment as x
import model as m
cfg=[('dry_heat',dict(scenario='dry_heat',eps=0.,velocity=False,K=0.,k=0.,fall=False,settle=False)),('cold_seed',dict(scenario='cold_seed')),('cold_surface',dict(scenario='cold_surface'))]
def profile(opts,n=3):
    p=cProfile.Profile();p.enable();x.run('probe',seconds=100.*n,dt=100.,**opts);p.disable(); st=pstats.Stats(p)
    rows=[dict(path=str(Path(f).name),line=l,function=n,primitive=v[0],calls=v[1],self=v[2],cumulative=v[3])for (f,l,n),v in st.stats.items()]
    return dict(totalCPUProfileS=st.total_tt,totalCalls=st.total_calls,cumulative=sorted(rows,key=lambda a:a['cumulative'],reverse=True)[:18],self=sorted(rows,key=lambda a:a['self'],reverse=True)[:18])
if __name__=='__main__':
 for name,opts in cfg:
    r=profile(opts);print(name,r['totalCPUProfileS'],[(a['function'],round(a['cumulative'],3),a['calls'])for a in r['cumulative'][:12]],flush=True)
