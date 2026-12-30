"""Use actual Q33 spherical moving dry-mass flux (not imposed winds)."""
import sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sphere'))
from model import Mesh,Parameters,state,run,equilibrium
from shared import Ledger,phase,qsat,CP,LS
def summary(mesh,m,ext):
    w,h=ext[0]/m,ext[1]/m
    t,v,i=phase(w,h,m/mesh.area*3.71)
    cog=(mesh.xyz*ext[0][:,None]).sum(axis=0)/ext[0].sum() if ext[0].sum()>0 else np.zeros(3)
    return dict(dry_kg=float(m.sum()),water_kg=float(ext[0].sum()),passive_enthalpy_J=float(ext[1].sum()),cloud_ice_kg=float(np.sum(i*m)),vapor_kg=float(np.sum(v*m)),centroid_lon_deg=float(np.degrees(np.arctan2(cog[1],cog[0]))),diagnostic_T_range_K=[float(t.min()),float(t.max())],water_mixing_range=[float(w.min()),float(w.max())],partition_residual_kg=float(abs(np.sum((i+v)*m)-ext[0].sum())))
def scenario(level,sign,terrain=False,dry=False,seconds=7200):
    mesh=Mesh(level);p=Parameters();xyz=mesh.xyz;z=1800*xyz[:,0] if terrain else np.zeros(mesh.n)
    if terrain:sigma=equilibrium(z,mesh,p,636/p.g)
    else:sigma=(1+sign*.025*xyz[:,1])*636/p.g
    sigma*=636/p.g*mesh.area.sum()/np.sum(sigma*mesh.area)
    q=state(sigma);m=sigma*mesh.area
    # initially a finite patch; no mass enters later. T initially same as thermostat.
    w=np.zeros(mesh.n) if dry else .00003+.0010*np.exp(-10*(1-xyz[:,0]))
    # Equal initial water across pressure sign cases by symmetry; no per-step renormalization.
    h=CP*p.temperature+LS*np.minimum(w,qsat(p.temperature,sigma*p.g))
    led=Ledger(m,w,h);initial=summary(mesh,m,led.ext)
    qn,logs=run(q,z,mesh,p,seconds,callback=led.callback)
    final=summary(mesh,qn[:,0]*mesh.area,led.ext)
    assert led.max_error<1e-12 and led.max_uniform_error<1e-12
    return dict(level=level,cell_count=mesh.n,sign=sign,terrain_equilibrium=terrain,dry=dry,seconds=seconds,initial=initial,final=final,dynamics=logs,ledger=dict(steps=led.steps,max_relative_inventory_residual=led.max_error,max_uniform_mixing_ratio_residual=led.max_uniform_error,max_outgoing_fraction=led.max_donor_fraction))
rows=[scenario(l,s) for l in (2,3) for s in (-1,0,1)]
rows+= [scenario(2,0,terrain=True),scenario(2,1,dry=True)]
for r in rows:
    if r['sign']==0:
        assert abs(r['initial']['cloud_ice_kg']-r['final']['cloud_ice_kg'])<1e-3
    if r['dry']: assert r['final']['cloud_ice_kg']==0 and r['final']['water_kg']==0
for l in (2,3):
    a,b,c=[r for r in rows if r["level"]==l and not r["terrain_equilibrium"] and not r["dry"]]
    shift=lambda r:r["final"]["centroid_lon_deg"]-r["initial"]["centroid_lon_deg"]
    assert shift(a)>shift(b)+.01 and shift(c)<shift(b)-.01
print(json.dumps(rows,indent=2))
