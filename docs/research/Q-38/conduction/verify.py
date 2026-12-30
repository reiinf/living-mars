"""Independent audit: energy reconstructed from primitive state and published Q34 baseline."""
import json, math
from model import *
sites=json.loads((base/'Q-28/results.json').read_text())
out={'baseline':{},'convergence':{},'analytic_slab':{},'independent':{}}
for name,site in sites.items():
    out['baseline'][name]={}
    for control,kw in {'sealed':{},'vent':{'G':1e-10},'warm':{'Trock':2.415 if name=='valles' else .353},'no_freeze':{'freeze':False}}.items():
        a=q.experiment(site,dt=15.,**kw);b=experiment(site,instant=True,dt=15.,**kw)
        err={key:abs(a[key]-b[key]) for key in ('t','w','s','ice','liquid','D','p','U','vent_CO2','vent_inert')}
        assert max(err.values())<1.e-6,err
        out['baseline'][name][control]=err
    print(name,'convergence',flush=True)
    by={}
    for L in (.1,.01):
        vals={}
        for n,dt in ((20,60),(40,30),(80,15),(160,7.5),(40,7.5),(80,7.5),(80,3.75)):
            a=experiment(site,length=L,dt=dt,n=n,hours=1.)
            vals[f'{n}/{dt}']={i:a[i] for i in ('t','w','ice','D','p','energy_residual_J','max_interface_ledger_J')}
        by[str(L)]=vals
    out['convergence'][name]=by
for L in (.1,.01):
    by={}
    for n,dt in ((20,60),(40,30),(80,15),(160,7.5)):
        slab=Slab(L,.039,1.5e6,n,dt,-8.)
        u0=slab.energy()
        for j in range(round(86400/dt)):
            slab.t=solve_banded((1,1),slab.M,slab.C*slab.t)
            t=(j+1)*dt
            if t not in (3600,14400,86400):continue
            alpha=.039/1.5e6
            f=1-sum(8/(math.pi**2*(2*m+1)**2)*math.exp(-alpha*t*((m+.5)*math.pi/L)**2) for m in range(200))
            pred=(slab.energy()-u0)/8;exp=30000*f
            by.setdefault(f'{n}/{dt}',{})[str(t)]={'pred':pred,'oracle':exp,'relative_error':abs(pred-exp)/exp}
    out['analytic_slab'][str(L)]=by
published=Path(__file__).with_name('results.json')
if not published.exists():raise FileNotFoundError('run.py must finish first')
maxes={key:0. for key in ('energy','water','salt','carbon','inert','volume','solid_U','interface')}
checks=0
for name,cases in json.loads(published.read_text()).items():
    s=sites[name];td=2.415 if name=='valles' else .353
    for label,final in cases.items():
        W=0. if label=='dry' else s['w'];S=0. if label=='dry' else s['s'];sc=S/W if W else 0
        Cv=1.05e6 if label=='phoenix' else .039/3.93e-8 if label=='lower_Cv' else 1.5e6
        init_T=td if label=='warm' else -8.
        p0=s['input']['p0'];ng=p0*.005/(R*(273.15+init_T));y=.8473013352655681 if name=='valles' else .8568554836267864
        for age,a in final['curve'].items():
            checks+=1
            solid= Cv*.02*sum(a['solid_profile_C'])/len(a['solid_profile_C'])
            U=(4180*a['liquid']+2100*a['ice']+850*a['s'])*a['t']-334000*a['ice']+(a['g']+a['n'])*29*a['t']+a['D']*(29*a['t']-20000)
            inlet=a['w']*((4180+850*sc)*td+(p0+1000)*(.001+sc/2160))
            err=abs(Cv*.02*init_T+ng*29*init_T+inlet-U-solid-a['exported_vent_enthalpy_J'])
            maxes['energy']=max(maxes['energy'],err)
            maxes['water']=max(maxes['water'],abs(W-a['remaining_water']-a['liquid']-a['ice']))
            maxes['salt']=max(maxes['salt'],abs(S-a['remaining_salt']-a['s']))
            maxes['carbon']=max(maxes['carbon'],abs(ng*y-a['D']-a['g']-a['vent_CO2']))
            maxes['inert']=max(maxes['inert'],abs(ng*(1-y)-a['n']-a['vent_inert']))
            maxes['volume']=max(maxes['volume'],abs(.005-a['V']-a['liquid']/1000-a['ice']/917-a['s']/2160))
            if label!='instant':maxes['solid_U']=max(maxes['solid_U'],abs(solid-a['solid_U']))
            maxes['interface']=max(maxes['interface'],a['max_interface_ledger_J'])
            assert all(a[i]>=-1e-10 for i in ('w','ice','liquid','s','D','g','n','V','remaining_water','remaining_salt'))
            if label in ('dry','disconnected'):assert abs(a['w'])<1e-12 and max(abs(t-init_T) for t in a['solid_profile_C'])<1e-6
            if label=='no_contact':assert max(abs(t-init_T) for t in a['solid_profile_C'])<1e-12
            if label=='no_freeze':assert a['ice']==0
            if 'vent' not in label:assert a['vent_CO2']==a['vent_inert']==0
assert maxes['energy']<.01 and max(maxes[i] for i in ('water','salt','carbon','inert','volume'))<1e-10
assert maxes['interface']<1e-7
out['independent']={'checks':checks,'max_absolute_residual':maxes}
with open(Path(__file__).with_name('verification.json'),'w') as f:json.dump(out,f,indent=2,sort_keys=True)
