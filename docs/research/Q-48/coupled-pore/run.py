"""Finite conditional sealed vs prescribed vent, thaw/closure and deterministic area sensitivity."""
import json,math
from pathlib import Path
from model import *
HERE=Path(__file__).parent
def snapshot(ns,ga,tubes,closure,vent=0.,diss=0.,pw=0.,gross=0.):
    st=[n.state() for n in ns];P=pressure(ns,ga,st)
    return dict(pores=[{**asdict(n),**{k:v for k,v in s.items() if k!='E'},'phase_E_check_J':s['E']} for n,s in zip(ns,st)],gases=[asdict(g) for g in ga],P_Pa=P,G=[conductance(e,ns,st,closure) for e in tubes],totals=totals(ns,ga),vent_work_J=vent,dissipated_J=diss,phase_work_J=pw,gross_water_kg=gross)
def run(mode='sealed',closure='all_solid',rho_hh=1610.,dt=15.,seconds=7200.,K=8.,vulnerable=.1,zero=False,cut=False,pc=(0.,0.),reverse=False):
    ns=[make(1.,.22,-10,rho_hh=rho_hh,Pc=pc[0]),make(.5,.10,-23,rho_hh=rho_hh,Pc=pc[1])]
    press=(10000.,10000.) if zero else (14000.,10000.)
    ga=[gas_at(n,p,n.state()['t']+273.15,mode) for n,p in zip(ns,press)]
    tube=Tube(0,1,.0004,.1,.004,vulnerable=vulnerable,count=0 if cut else 1,K=K)
    if reverse:ns=ns[::-1];ga=ga[::-1];tube=replace(tube,a=1,b=0)
    tubes=[tube];initial=snapshot(ns,ga,tubes,closure);curve={'0.0':initial}
    nsteps=round(seconds/dt)
    if not math.isclose(nsteps*dt,seconds,abs_tol=1e-8):raise ValueError('horizon')
    err={'water_kg':0.,'salt_kg':0.,'combined_J':0.,'phase_energy_J':0.};vent=diss=pw=gross=0.;Re=entrance=0.;events={k:None for k in ('G_open_poststep_s','first_liquid_transport_step_end_s','receiver_eutectic_reached_s','receiver_hydrate_exhausted_s')}
    ri=0 if reverse else 1
    for i in range(nsteps):
        ns,ga,diag=step(ns,tubes,ga,dt,closure)
        vent+=diag['vent_work_J'];diss+=diag['dissipated_J'];pw+=diag['phase_work_J'];gross+=sum(x['water_kg'] for x in diag['moves'])
        Re=max(Re,*[x['Re_nominal'] for x in diag['moves']]);entrance=max(entrance,*[x['entry_ratio'] for x in diag['moves']])
        s=[n.state() for n in ns];t=(i+1)*dt
        vals={'G_open_poststep_s':conductance(tube,ns,s,closure)>0.,'first_liquid_transport_step_end_s':any(x['water_kg']>0 for x in diag['moves']),'receiver_eutectic_reached_s':s[ri]['t']>=cold.TE-1e-8,'receiver_hydrate_exhausted_s':s[ri]['hh_salt']<1e-10}
        for k,b in vals.items():
            if b and events[k] is None:events[k]=t
        tt=totals(ns,ga)
        for k in ('water_kg','salt_kg'):err[k]=max(err[k],abs(tt[k]-initial['totals'][k]))
        err['combined_J']=max(err['combined_J'],abs(tt['combined_J']+vent-initial['totals']['combined_J']))
        err['phase_energy_J']=max(err['phase_energy_J'],*(abs(n.E-x['E']) for n,x in zip(ns,s)))
        if t in (15.,30.,60.,300.,600.,900.,1800.,3600.,7200.,14400.) or i==nsteps-1:curve[str(t)]=snapshot(ns,ga,tubes,closure,vent,diss,pw,gross)
    return dict(mode=mode,closure=closure,rho_hh=rho_hh,dt=dt,seconds=seconds,edges=[asdict(e) for e in tubes],events=events,max_balance=err,max_Re_nominal=Re,max_entry_ratio=entrance,curve=curve)
def main():
    cases={}
    for mode in ('sealed','vented'):
        for closure in ('all_solid','ice_only'):
            cases[mode+'_'+closure]=run(mode,closure)
    cases['zerohead_noheat']=run('sealed',K=0.,zero=True,seconds=900.)
    cases['isolated_noheat']=run('sealed',K=0.,seconds=900.)
    cases['cut_conductive']=run('sealed',cut=True,seconds=3600.)
    cases['rho1590']=run('sealed',rho_hh=1590.,seconds=3600.)
    cases['rho1654']=run('sealed',rho_hh=1654.,seconds=3600.)
    cases['reverse']=run('sealed',reverse=True,seconds=3600.)
    cases['capillary']=run('vented',pc=(0.,1000.),seconds=3600.)
    cases['ref15']=run('sealed',dt=15.,seconds=3600.)
    cases['ref7.5']=run('sealed',dt=7.5,seconds=3600.)
    cases['ref3.75']=run('sealed',dt=3.75,seconds=3600.)
    (HERE/'results.json').write_text(json.dumps(cases,indent=2,sort_keys=True)+'\n')
    for k,c in cases.items():
        f=c['curve'][str(c['seconds'])];print(k,c['events'],f['gross_water_kg'],[x['W'] for x in f['pores']],[x['t'] for x in f['pores']],f['P_Pa'],c['max_balance'],flush=True)
if __name__=='__main__':main()
