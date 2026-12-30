"""Primary cold NaCl viscosity anchors, held out interpolation and actual Q42 sensitivity.
No capillary geometry or vacuum-pressure property inference. Python stdlib only."""
from pathlib import Path
import math, json, sys, importlib.util
from dataclasses import replace
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'Q-42/hydraulic'))
from model import Tube,Gas,make,phase,conductance,step,totals,pressure_state,liquid_proposals,R
spec=importlib.util.spec_from_file_location('q42_hydraulic_run',HERE.parents[1]/'Q-42/hydraulic/run.py')
runner=importlib.util.module_from_spec(spec);sys.modules[spec.name]=runner;spec.loader.exec_module(runner)
evolve=runner.evolve
OBS=json.loads((HERE/'observations.json').read_text())
MW=.05844277
LIMIT=3*MW/(1+3*MW)*100

def weights(p):
    return p/100/(1-p/100)

def interp(a,b,t):
    # log(mu) affine in 1/T; only bracket interpolation
    T0,y0=a;T1,y1=b
    if not T0<t<T1:raise ValueError("outside bracket")
    x=(1/(t+273.15)-1/(T0+273.15))/(1/(T1+273.15)-1/(T0+273.15))
    return math.exp(math.log(y0)+(math.log(y1)-math.log(y0))*x)

def trial(wt,T,mu,mode='sealed',hours=4.,dt=15.,r=.0004,pair=(14000.,10000.),su=(0.,0.)):
    # exact actual Q42; constant viscosity at initial lookup, not dynamic transport law
    nodes=[make(w,w*weights(wt),D,T,.005,15000.) for w,D in [(1.5,.001),(.5,.0003)]]
    gs=[Gas(p*phase(n)['void']/(R*(T+273.15)),T+273.15) if mode=='sealed' else Gas(0.,T+273.15,ambient_Pa=p) for n,p in zip(nodes,pair)]
    e=Tube(0,1,r,.1,mu)
    props=liquid_proposals(nodes,[e],list(pair),list(su),dt)
    result=evolve(nodes,[e],gs,list(su),dt,hours)
    # strip many heavy checkpoints; retain exact initial/quarter-hour/last + error ledger
    keep={k:v for k,v in result['curve'].items() if float(k) in (0.,.25,1.,hours)}
    result['curve']=keep
    return {'initial_nominal_flow_m3_s':props[0]['G']*props[0]['driving_Pa'],'initial_proposal':props[0],**result}

def main():
    rows=OBS['rows']; tests=[]
    for wt,tf,m25,m5,m10,m15 in rows[1:]:
        pred=interp((-15,m15),(-5,m5),-10)
        tests.append(dict(wt=wt,T_C=-10,train_C=[-15,-5],actual=m10,pred=pred,percent_error=(pred/m10-1)*100))
    wt=21.8; val=3.5
    pred=2.7+(3.6-2.7)*(wt-14.3)/(23.3-14.3)
    tests.append(dict(wt=wt,T_C=-5,train_wt=[14.3,23.3],actual=val,pred=pred,percent_error=(pred/val-1)*100))
    cases={}
    for mode in ('sealed','vented'):
        for mu in (.0018,.0027):
            cases[f'{mode}_{mu}']=trial(14.3,-5,mu,mode)
    for r in (.0002,.0008):
        # laminar checks true; may reject wider one; record rather than override
        key=f'radius_{r}'
        try:cases[key]=trial(14.3,-5,.0027,'vented',hours=.25,r=r)
        except ValueError as ex: cases[key]={'rejected':str(ex)}
    # equal head and lower positive pressure with same pressure difference are not real vacuum claims
    cases['zerohead']=trial(14.3,-5,.0027,'vented',hours=.25,pair=(10000.,10000.))
    cases['lowpressure']=trial(14.3,-5,.0027,'vented',hours=.25,pair=(636.,600.))
    # same geometry with measured absolute pressure gap scaled down; direct ratio oracle
    cases['smallhead_highp']=trial(14.3,-5,.0027,'vented',hours=.25,pair=(10036.,10000.))
    # Explicit checks Q42 phase domain
    rejects={}
    for wt,T in [(21.8,-5),(23.3,-5),(14.3,25),(14.3,-15)]:
        try:make(1.,weights(wt),0.,T,.005,15000.);rejects[f'{wt}/{T}']='unexpected admitted'
        except ValueError as ex:rejects[f'{wt}/{T}']=str(ex)
    for key,v in cases.items():
        if 'rejected' in v:continue
        assert max(v['max_balance'][k] for k in ('w','s','D')) < 1e-10
        assert v['max_balance']['combined_J']<1e-5
        assert all(min(x['pressure_Pa'])>=0 for x in v['curve'].values())
    for mode in ('sealed','vented'):
        old,new=(cases[f'{mode}_{mu}'] for mu in (.0018,.0027))
        assert abs(new['initial_nominal_flow_m3_s']/old['initial_nominal_flow_m3_s']-2/3)<1e-12
    assert abs(cases['lowpressure']['initial_nominal_flow_m3_s']-cases['smallhead_highp']['initial_nominal_flow_m3_s'])<1e-18
    assert cases['zerohead']['initial_nominal_flow_m3_s']==0.
    assert not any(v=='unexpected admitted' for v in rejects.values())
    snapshot=[('Valles',156.517,10.949,7.947,.12),('Hellas',181.313,12.088,23.937,.24),('Olympus',28.891,-17.605,.095909,.025)]
    diag=[]
    for name,p_mbar,t,w,s in snapshot:
        wt=100*s/(w+s);m=s/(w*MW)
        diag.append(dict(site=name,global_age=145.7205,pressure_mbar=p_mbar,temperature_C=t,liquid_kg_m2=w,salt_kg_m2=s,wt_percent=wt,molality=m,within_Q42_thermochemical_scalar_limits=(-15<=t<=20 and m<=3),within_measured_table_bracket=False,reason='Positive T, much less concentrated than measured cold subset; no wet geometry' if t>0 else 'Below coldest measurement and Q42 temperature; molality exceeds Q42 maximum; no wet geometry'))
    result={'scenario_scalar_diagnostic':diag,'limit_wt_percent':LIMIT,'rows_with_molality':[dict(wt=r[0],molality=weights(r[0])/MW) for r in rows], 'holdouts':tests,'cases':cases,'phase_rejections':rejects}
    (HERE/'results.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('Q42 cap wt%',LIMIT,'holdouts',tests,'rejects',rejects)
    for k,v in cases.items():
        if 'rejected' in v:print(k,v);continue
        a=v['curve']; print(k, 'flow',v['initial_nominal_flow_m3_s'], 'w15m',a['0.25']['water_by_cell_kg'][1],'wlast',a[list(a)[-1]]['water_by_cell_kg'][1], 'balance',v['max_balance'])
if __name__=='__main__':main()
