"""Deterministic finite-volume controls, no field parameter inference."""
from model import *
import json
HERE=Path(__file__).parent

def vent(p):return Gas(0,275.,ambient_Pa=p)
def sealed(n,p):return Gas(p*phase(n)['void']/(R*275.15),275.15)

def pair(mode='sealed',dt=15.,hours=4.,radius=.0004,length=.1,mu=.0018,g=3.71,reverse=False,freeze=True):
    n=[make(1.5,.015,.001,2,.005,15000,z=0.),make(.5,.005,.0003,2,.005,15000,z=0.)]
    su=[0.,0.];p=[14000.,10000.]
    if mode=='zero':p=[10000.,10000.]
    if mode in ('downhill','uphill'):
        p=[10000.,10000.];n=[replace(n[0],z=1. if mode=='downhill' else -1.),n[1]]
    if mode=='capillary':p=[10000.,10000.];su=[capillary_pressure(.0005),capillary_pressure(.0001)]
    ga=[sealed(x,y) if mode=='sealed' else vent(y) for x,y in zip(n,p)]
    edges=[Tube(0,1,radius,length,mu,count=0 if mode=='cut' else 1)]
    if reverse:n=n[::-1];ga=ga[::-1];su=su[::-1];edges=[replace(edges[0],a=1,b=0)]
    return evolve(n,edges,ga,su,dt,hours,g,freeze)

def evolve(n,edges,ga,su,dt,hours,g=3.71,freeze=True):
    init=totals(n,ga,su,g,freeze);n0=n.copy();g0=ga.copy();curve={};maxb={k:0. for k in ('w','s','D','combined_J')};max_thermal=0.;work=diss=vol=phasework=0.;minicefactor=1.;opening=None;maxRe=0.;maxEntry=0.
    def snapshot():
        a=[phase(x,freeze) for x in n]
        return {'water_by_cell_kg':[x.w for x in n],'salt_by_cell_kg':[x.s for x in n],'carbon_by_cell_mol':[x.D for x in n],'T_C':[x['t'] for x in a],'ice':[x['ice'] for x in a],
         'pressure_Pa':pressure_state(n,ga,freeze),'gas_T_K':[x.T for x in ga],'void_m3':[x['void'] for x in a],
         'G':[conductance(e,n,a) for e in edges],'energy_J':[x.E for x in n],'gas_energy_J':[x.U() for x in ga],**totals(n,ga,su,g,freeze),
         'vent_work_J':work,'dissipated_J':diss,'phase_work_J':phasework,'gross_volume_m3':vol}
    curve['0.0']=snapshot()
    for i in range(round(hours*3600/dt)):
        n,ga,di=step(n,edges,ga,su,dt,g,freeze);maxRe=max(maxRe,*[a['Re_nominal'] for a in di['moves']]);maxEntry=max(maxEntry,*[a['entry_length_ratio'] for a in di['moves']]);work+=di['vent_work_J'];diss+=di['dissipated_J'];vol+=sum(a['volume_m3'] for a in di['moves']);phasework+=di['phase_work_J']
        q=totals(n,ga,su,g,freeze)
        for k in ('w','s','D'):maxb[k]=max(maxb[k],abs(q[k]-init[k]))
        maxb['combined_J']=max(maxb['combined_J'],abs(q['combined_J']-init['combined_J']+work))
        max_thermal=max(max_thermal,*[abs(phase(x,freeze)['Echeck']-x.E) for x in n])
        if opening is None and any(a['volume_m3']>0 for a in di['moves']):opening=i*dt
        if abs((i+1)*dt/900-round((i+1)*dt/900))<1e-10:curve[str((i+1)*dt/3600)]=snapshot()
    return dict(initial=init,initial_nodes=[x.__dict__ for x in n0],initial_gases=[x.__dict__ for x in g0],suctions_Pa=su,tubes=[e.__dict__ for e in edges],max_balance=maxb,max_phase_residual_J=max_thermal,first_flow_s=opening,max_Re_nominal=maxRe,max_entry_length_ratio=maxEntry,curve=curve)

def thaw(dt=15.,hours=4.):
    n=[make(1.5,.015,.001,4,.004,10000),make(.45,.0045,.0001,-5,.005,5000),make(0,0,0,4,.004,150000)]
    ga=[vent(10000) for _ in n];su=[0.,400.,1000.]
    e=[Tube(0,1,.0005,.1,.0018,vulnerable=.05,K=1.5),Tube(1,2,.0005,.1,.0018,vulnerable=.05,K=8.)]
    return evolve(n,e,ga,su,dt,hours)

if __name__=='__main__':
    cases={k:pair(k) for k in ('sealed','vented','zero','downhill','uphill','capillary','cut')}
    extra={'mirror':pair(reverse=True),'earth':pair('downhill',g=9.81),'zero_g':pair('downhill',g=0.),'radius_half':pair('vented',radius=.0002),
      'length_double':pair('vented',length=.2),'mu_double':pair('vented',mu=.0036),'thaw':thaw()}
    refine={str(d):pair(dt=d) for d in (60.,30.,7.5)}
    result=dict(cases=cases,extra=extra,refinement=refine)
    (HERE/'results.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    for k,v in {**cases,**extra}.items():
        y=v['curve']['4.0'];print(k,y['water_by_cell_kg'],y['pressure_Pa'],y['dissipated_J'],v['max_balance']['combined_J'],v['first_flow_s'])
