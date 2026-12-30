"""Bounded reference liquid properties, independent evidence, actual Q42 finite controls.
No pressure correction, no inferred permeability, no regional flow prediction."""
import json, math, sys, importlib.util
from pathlib import Path
HERE=Path(__file__).resolve().parent
QR=HERE.parents[1]
OBS=json.loads((HERE/'observations.json').read_text())
CTX=json.loads((QR/'Q-44/context/snapshot.json').read_text())
MW=.05844277
# All correlations stay inside the measured interpolation rectangle.
def interp(vals,x,log=False,inverse=False):
    if not math.isfinite(x) or len(vals)<2 or not vals[0][0]<=x<=vals[-1][0]:
        raise ValueError('outside measurement bracket')
    for (a,y),(b,z) in zip(vals,vals[1:]):
        if a<=x<=b:
            f=(1/x-1/a)/(1/b-1/a) if inverse else (x-a)/(b-a)
            return math.exp((1-f)*math.log(y)+f*math.log(z)) if log else (1-f)*y+f*z
    raise AssertionError('bracket')
A=OBS['primaryA']['rows']; B=OBS['primaryB']['rows']
def estimate(t,m,prop='eta',rows=A):
    if prop not in ('eta','rho'):raise ValueError('property')
    ix=3 if prop=='eta' else 2
    table=[]
    for T in sorted({r[0] for r in rows}):
        rr=sorted((r[1],r[ix]) for r in rows if r[0]==T)
        table.append((T,interp(rr,m,log=prop=='eta')))
    return interp(table,t,log=prop=='eta',inverse=prop=='eta')
def estimateB(t,m,rows=B,Tkeys=(278.15,283.15,288.15,293.15)):
    vals=[(T,interp([(r[0],r[1+j]) for r in rows],m)) for j,T in enumerate(Tkeys)]
    return interp(vals,t)
def score(actual,pred):return {'measured':actual,'predicted':pred,'error':pred-actual,'rel_pct':100*(pred/actual-1)}
def tests():
    out={}
    out['A_holdout_concentration']=[dict(T_K=r[0],m=r[1],prop=p,**score(r[i],estimate(r[0],r[1],p,[x for x in A if x[1] not in (.15,.25)]))) for r in A if r[1] in (.15,.25) for p,i in [('rho',2),('eta',3)]]
    out['A_holdout_temperature']=[dict(T_K=r[0],m=r[1],prop=p,**score(r[i],estimate(r[0],r[1],p,[x for x in A if x[0]!=293.15]))) for r in A if r[0]==293.15 for p,i in [('rho',2),('eta',3)]]
    out['external_density_B_vs_A']=[dict(T_K=T,m=r[0],**score(r[j],estimate(T,r[0],'rho'))) for r in B if .05<=r[0]<=.3 for j,T in [(2,283.15),(3,288.15),(4,293.15)]]
    out['B_holdout_concentration']=[dict(T_K=T,m=B[1][0],**score(B[1][j],estimateB(T,B[1][0],[B[0],B[2]]))) for j,T in enumerate((278.15,283.15,288.15,293.15),1)]
    out['B_holdout_temperature']=[dict(T_K=288.15,m=r[0],**score(r[3],interp([(283.15,r[2]),(293.15,r[4])],288.15))) for r in B]
    out['external_C_vs_A']=[dict(group=r[0],T_K=298.15,m=r[1],prop=p,**score(r[i]*scale,estimate(298.15,r[1],p))) for r in OBS['primaryC']['rows'] for p,i,scale in [('rho',2,1000),('eta',3,1)]]
    return out

sys.path.insert(0,str(QR/'Q-42/hydraulic'))
from model import Tube,Gas,make,phase,conductance,step,totals,pressure_state,liquid_proposals,R
spec=importlib.util.spec_from_file_location('q42_warm_run',QR/'Q-42/hydraulic/run.py')
runner=importlib.util.module_from_spec(spec);sys.modules[spec.name]=runner;spec.loader.exec_module(runner)
def trial(rs,T_C,mu,base,mode,r=.0004,dp=400.,dz=0.,suctions=(0.,0.),dt=15.,hours=4.):
    # identical finite stocks for each property comparison; open vs closed gas scenario.
    p=(base+dp,base); z=(dz,0.)
    nodes=[make(w,w*rs,D,T_C,.005,15000.,z=z[i]) for i,(w,D) in enumerate([(1.5,.001),(.5,.0003)])]
    gases=[Gas(p_i*phase(n)['void']/(R*(T_C+273.15)),T_C+273.15) if mode=='sealed' else Gas(0.,T_C+273.15,ambient_Pa=p_i) for n,p_i in zip(nodes,p)]
    edge=Tube(0,1,r,.1,mu)
    proposal=liquid_proposals(nodes,[edge],list(p),list(suctions),dt)[0]
    v=runner.evolve(nodes,[edge],gases,list(suctions),dt,hours)
    # retain independently checkable four snapshots + full-run maxima
    v['curve']={k:a for k,a in v['curve'].items() if float(k) in (0.,.25,1.,hours)}
    return {'pressure_scenario':'Pgas0=P_air_proxy+dp, Pgas1=P_air_proxy; not observed pore pressure/gradient','site_boundary_Pa':base,'pressure_difference_Pa':dp,'height_difference_m':dz,'initial_proposal':proposal,'nominal_volume_m3_s':proposal['G']*proposal['driving_Pa'],**v}

def main():
    validation=tests()
    sites={};cases={}
    for s in CTX['rows']:
        name=s['siteId'];t=s['groundTempC']+273.15;rs=s['saltDissolvedKgM2']/s['waterLiquidKgM2'];m=rs/MW
        x={'T_K':t,'molality':m,'wt_fraction':s['bulkLiquidSaltMassFraction'],'air_Pa':s['airPressurePa'],'liquid_kg_m2':s['waterLiquidKgM2'],'Q42_additive_rho_kg_m3':(1+rs)/(.001+rs/2160)}
        try:
            mu=estimate(t,m);rhoA=estimate(t,m,'rho');rhoB=estimateB(t,m)
        except ValueError as exc:
            x.update(status='out_of_domain',reason=str(exc));sites[name]=x;continue
        x.update(status='T/composition interpolated at lab pressure, scenario-only at site pressure',mu_lab_mPa_s=mu,rho_A_lab=rhoA,rho_B_100kPa=rhoB,rhoB_vs_additive_pct=100*(rhoB/x['Q42_additive_rho_kg_m3']-1),Pe_not_evaluated=True)
        sites[name]=x
        mu*=1e-3;base=s['airPressurePa'];Tc=t-273.15
        for mode in ('sealed','vented'):
            for tag,muv in [('warm',mu),('Q42_const',.0018),('cold_viscosity_only',.0027)]:
                cases[name+'/'+mode+'/'+tag]=trial(rs,Tc,muv,base,mode)
        for tag,kw in [('half_r',{'r':.0002}),('double_r',{'r':.0008}),('equal_head',{'dp':0.}),('gravity_only',{'dp':0.,'dz':.1}),('capillary_only',{'dp':0.,'suctions':(300.,700.)}),('pressure100kPa',{}),('mu_plus5pct',{}),('mu_minus5pct',{})]:
            p=100000. if tag=='pressure100kPa' else base
            muv=mu*(1.05 if tag=='mu_plus5pct' else .95 if tag=='mu_minus5pct' else 1.)
            cases[name+'/vented/'+tag]=trial(rs,Tc,muv,p,'vented',hours=.25,**kw)
    out={'snapshot_utc':CTX['utc'],'snapshot_head':CTX['head'],'sites':sites,'validation':validation,'cases':cases}
    (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(sites)
    for k,v in validation.items():print(k,len(v),'max pct',max(abs(y['rel_pct']) for y in v),'max abs',max(abs(y['error']) for y in v))
    for k,v in cases.items():print(k,v['nominal_volume_m3_s'],v['curve']['0.25']['water_by_cell_kg'][1]-.5,v['curve'][str(max(float(t) for t in v['curve']))]['water_by_cell_kg'][1]-.5,v['max_balance']['combined_J'])
if __name__=='__main__':main()
