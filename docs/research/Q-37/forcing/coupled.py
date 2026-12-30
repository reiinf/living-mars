"""One flat-sphere coupled, dry illustrative experiment, not IX weather."""
from model import *
import importlib.util,sys,json
from pathlib import Path
from time import perf_counter
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q37_core_forcing',HERE.parent/'core'/'thermo.py')
core=importlib.util.module_from_spec(spec);sys.modules[spec.name]=core;spec.loader.exec_module(core)
p=core.Parameters();m=core.Mesh(2);f=Forcing()
q0=core.state(636/p.g,210.,m,p);s0=np.full(m.n,210*f.surface_capacity);w=m.area/m.area.sum()
def run(split,forcing):
    q=q0.copy();s=s0.copy()
    t=0.;ledger={};maxwind=0;steps=0;start=perf_counter()
    while t<SOL:
        dt=min(SOL-t,split)
        q,s,L=source(q,s,m.xyz,p.cp,t,dt/2,forcing,90)
        q,r=core.run(q,np.zeros(m.n),m,p,dt)
        q,s,L2=source(q,s,m.xyz,p.cp,t+dt/2,dt/2,forcing,90)
        for k in L:ledger[k]=ledger.get(k,0)+w@(L[k]+L2[k])
        maxwind=max(maxwind,r['peak_speed']);steps+=r['steps'];t+=dt
    S,U,T,P=core.vars(q,p)
    change=w@(q[:,4]-q0[:,4]+s-s0)
    net=ledger['surfaceSW']+ledger['airSW']-ledger['OLR']
    return q,s,dict(steps=steps,elapsed_s=perf_counter()-start,air_T_range_K=[float(T.min()),float(T.max())],
                    surface_T_range_K=[float(s.min()/f.surface_capacity),float(s.max()/f.surface_capacity)],
                    pressure_Pa_range=[float(p.g*S.min()),float(p.g*S.max())],peak_speed_ms=maxwind,
                    end_wind_rms_ms=float(np.sqrt(w@np.sum(U*U,axis=1))),
                    mass_column_residual_kgm2=float(w@(S-q0[:,0])),
                    combined_ledger_Jm2=ledger,storage_change_Jm2=float(change),
                    energy_residual_Jm2=float(change-net),
                    sw_residual_Jm2=float(ledger['incident']-ledger['surfaceSW']-ledger['airSW']-ledger['reflectedSW']))
out={};states=[]
for split in [1800,900,450]:
    q,s,r=run(split,f);out[str(split)]=r;states.append((q,s))
for key,(q,s) in zip(['1800','900'],states):
    qf,sf=states[-1]
    out[key]['air_T_RMS_vs450_K']=float(np.sqrt(w@(core.vars(q,p)[2]-core.vars(qf,p)[2])**2))
    out[key]['surface_T_RMS_vs450_K']=float(np.sqrt(w@((s-sf)/f.surface_capacity)**2))
_,_,out['transparent_air_control']=run(1800,Forcing(absorptivity=0,sw_air=0,sensible=0))
assert out['transparent_air_control']['peak_speed_ms']<1e-10
for v in out.values():
    assert abs(v['mass_column_residual_kgm2'])<1e-9 and abs(v['energy_residual_Jm2'])<1e-6 and abs(v['sw_residual_Jm2'])<1e-6
(HERE/'coupled-results.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
