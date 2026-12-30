"""True core shared flux: pressure and temperature perturbations; passive water.
No external wind forcing, water injection, or latent feedback. Reproducible.
"""
import sys,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'core'))
import thermo as core
from shared import Ledger,partition,LS
SOL=88775.244

def summarize(mesh,q,p,ext):
    s,u,T,_=core.vars(q,p)
    m=s*mesh.area;w=ext[0]/m
    v,i=partition(w,T,p.g*s)
    cog=(mesh.xyz*ext[0][:,None]).sum(axis=0)/ext[0].sum() if ext[0].sum()>0 else np.zeros(3)
    return dict(dry_kg=float(m.sum()),water_kg=float(ext[0].sum()),cloud_ice_kg=float(i@m),vapor_kg=float(v@m),diagnostic_latent_J=float(LS*(v@m)),centroid_lon_deg=float(np.degrees(np.arctan2(cog[1],cog[0]))),T_range_K=[float(T.min()),float(T.max())],water_mixing_range=[float(w.min()),float(w.max())],water_rms_variation=float(np.sqrt(m@((w-(ext[0].sum()/m.sum()))**2)/m.sum())),cloud_fraction=float(mesh.area@(i>0)/mesh.area.sum()),partition_relative_residual=float(abs((i+v)@m-ext[0].sum())/max(1.,ext[0].sum())))

def scenario(level,kind,sign=0,seconds=7200):
    mesh=core.Mesh(level);p=core.Parameters();xyz=mesh.xyz;z=np.zeros(mesh.n)
    s=np.full(mesh.n,636/p.g);T=np.full(mesh.n,210.)
    if kind=='pressure':s*=1+sign*.025*xyz[:,1]
    if kind=='thermal':T+=sign*5*xyz[:,1]
    if kind=='long':T+=sign*2*xyz[:,1]
    s*=636/p.g*mesh.area.sum()/np.sum(s*mesh.area)
    q=core.state(s,T,mesh,p)
    m=s*mesh.area
    w=.00003+.0010*np.exp(-10*(1-xyz[:,0]))
    if kind=='dry': w*=0
    if kind=='rare':w=.000001+.00065*np.exp(-30*(1-xyz[:,0]))
    if kind in ('dry','rare'):T+=sign*5*xyz[:,1];q=core.state(s,T,mesh,p)
    ledger=Ledger(m,w);initial=summarize(mesh,q,p,ledger.ext)
    energy_stats=dict(stage1_energy_flux_residual=0.,stage2_energy_flux_residual=0.)
    def audit(old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh,energy_flux1,energy_flux2,heat1,heat2,old_energy,stage1_energy,final_energy):
        ledger.callback(old_sigma,stage1_sigma,final_sigma,mass_flux1,mass_flux2,dt,mesh)
        def delta(flux,heat):
            return dt*(np.bincount(mesh.r,weights=flux,minlength=mesh.n)-np.bincount(mesh.l,weights=flux,minlength=mesh.n))/mesh.area + dt*heat
        pred1=old_energy+delta(energy_flux1,heat1)
        predf=.5*(old_energy+stage1_energy+delta(energy_flux2,heat2))
        for k,actual,pred in [('stage1_energy_flux_residual',stage1_energy,pred1),('stage2_energy_flux_residual',final_energy,predf)]:
            energy_stats[k]=max(energy_stats[k],float(np.max(abs(actual-pred)/abs(old_energy))))
    heat=(lambda t: sign*10*xyz[:,1]) if kind=='heat' else None
    qn,logs=core.run(q,z,mesh,p,seconds,on_flux=audit,heat=heat)
    assert max(energy_stats.values())<2e-12
    final=summarize(mesh,qn,p,ledger.ext)
    assert ledger.stats['inventory_error']<2e-12 and ledger.stats['uniform_error']<2e-12
    assert ledger.stats['stage1_uniform_error']<2e-12 and ledger.stats['stage2_uniform_error']<2e-12
    assert min(final['water_mixing_range'])>=0
    if kind=='dry': assert final['cloud_ice_kg']==0 and final['water_kg']==0
    if kind=='rare': assert 0<initial['cloud_fraction']<.02 and 0<final['cloud_fraction']<.02
    return dict(level=level,cells=mesh.n,kind=kind,sign=sign,seconds=seconds,initial=initial,final=final,dynamics=logs,ledger=dict(steps=ledger.steps,**ledger.stats,**energy_stats))

if __name__=='__main__':
    rows=[]
    for l in (2,3,4):
        for k,s in [('pressure',-1),('pressure',0),('pressure',1),('thermal',-1),('thermal',1),('heat',-1),('heat',1),('dry',1),('rare',1)]:
            row=scenario(l,k,s);rows.append(row); print(json.dumps(row),flush=True)
    for level in (2,3,4):
        def pick(kind,sign):return next(r for r in rows if r['level']==level and r['kind']==kind and r['sign']==sign)
        shift=lambda r:r['final']['centroid_lon_deg']-r['initial']['centroid_lon_deg']
        for kind in ('pressure','thermal'):
            assert shift(pick(kind,-1))>shift(pick('pressure',0))+.005
            assert shift(pick(kind,1))<shift(pick('pressure',0))-.005
        assert shift(pick('heat',-1))>shift(pick('heat',1))
    for level in (1,2):
        row=scenario(level,'long',1,11*SOL);print(json.dumps(row),flush=True)
