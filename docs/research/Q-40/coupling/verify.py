"""Independent primitive state accounting + explicit source competition controls."""
import json, math
from pathlib import Path
from run import *
P=json.loads((Path(__file__).resolve().parents[2]/'Q-19/thermal/params.json').read_text())
def flatten(x):
    if 'initial_inventory' in x:yield x
    else:
        for v in x.values():yield from flatten(v)
def oracle(r,key):
    ns=r[key+'_nodes'] if key=='initial' else r['nodes'];g=r['initial_gas'] if key=='initial' else r['gas'];T=g['T'];t=T-273.15
    gasE=(29*(g['n']+g['inert'])+1410*g['w'])*t+(2501000.-8.31446261815324/.01801528*273.15)*g['w']
    maxe=abs(gasE-g['E']);n=g['n'];w=g['w'];salt=0.;E=gasE
    for a in ns:
        t=a['T']-273.15; i=a['ice'];w+=a['water'];s=a['salt'];salt+=s;n+=a['carbon'];
        if a['kind']=='brine':
            eq=0. if t>=0 else max(0.,a['water']-s*(1-(1.78*(-t)-.0442*t*t+.000557*(-t)**3)/100)/((1.78*(-t)-.0442*t*t+.000557*(-t)**3)/100))
            assert abs(eq-i)<1e-10 and abs(a['liquid']+i-a['water'])<1e-14
            val=(a['cap']+4180*a['liquid']+2100*i+850*s+29*a['carbon'])*t-334000*i-20000*a['carbon']
            assert s/(a['liquid']*.05844277)<=3+1e-12
        elif a['kind']=='frost':val=a['cap']*t+a['water']*(2100*t-334000);assert i==a['water']
        else:
            eps=P['weakFreundlich'][a['iso']]['epsK'];val=a['cap']*t+a['water']*(2100*t+2501000.-8.31446261815324*eps/.01801528)
        solid=sum(a['solid_profile_C'])*a['solid_node_capacity'];maxe=max(maxe,abs(val-a['node_energy']),abs(solid-a['solid_energy']));E+=val+solid
        assert min(a['water'],a['salt'],a['carbon'])>=0
    return (n,w,salt,E),maxe

def main():
    records=list(flatten(json.loads((Path(__file__).parent/'results.json').read_text())))
    maxerr=[0.]*4;maxprimitive=0.;maxphase=0.;maxledger=[0.]*4;count=0
    for r in records:
        a,ae=oracle(r,'initial');b,be=oracle(r,'final');maxprimitive=max(maxprimitive,ae,be)
        maxerr=[max(z,abs(x-y)) for z,x,y in zip(maxerr,a,b)];maxledger=[max(x,y) for x,y in zip(maxledger,r['max_inventory_residual'])];maxphase=max(maxphase,r['max_network_phase_diff']);count+=1
        g=r['gas'];V=r['initial_gas']['V'];assert abs(g['pC']-g['n']*8.31446261815324*g['T']/V)<1e-10 and abs(g['pW']-g['w']*8.31446261815324/.01801528*g['T']/V)<1e-10
    assert maxerr[0]<1e-12 and maxerr[1]<1e-12 and maxerr[2]<1e-12 and maxerr[3]<2e-6 and maxprimitive<1e-6 and maxphase<1e-8
    r=json.loads((Path(__file__).parent/'results.json').read_text());c=r['competition'];sim=c['sim']['transfers'];assert sim==c['sim_reverse']['transfers'] and c['sim']['gas']['n']==0 and abs(sim['b'][0]/sim['a'][0]-2)<1e-13
    assert c['seq']['transfers']['b'][0]==c['seq_reverse']['transfers']['a'][0]==0
    # release from one node must not be respent in same simultaneous source update
    g=Gas.new(1e-5,600.,0.,64000.,260.);n0=g.n
    a=newnode('uptake','brine',273.8,.12,.004,0.,cap=3000.,lc=.1)
    b=newnode('return','brine',273.8,.00012,.000004,.000001,cap=3000.,lc=.1)
    grant,sc=exchange(g,[a,b],20.)
    assert grant[0][0]==n0 and grant[1][0]<0 and abs(g.n+grant[1][0])<1e-15
    # independent simple closed form when dry and no thermal contact
    for k in ('isolated','dry'):
        o=r[k];assert o['initial_inventory']==o['final_inventory'] and all(not any(v) for v in o['transfers'].values())
    assert r['desorb']['transfers']['loaded-ads'][3]>0 and r['desorb']['transfers']['warm-frost'][3]>0
    assert r['normal']['30.0-exchange-first']['transfers']==r['reverse']['transfers']
    # explicit rejection outside valid ranges, no silent extrapolation
    rejected=[]
    for flag in ('ads-domain','pure-brine','high-molality','empty-gas','invalid-thermal-exchange'):
        try:
            if flag=='ads-domain':
                g=Gas.new(2.,600.,100.,40.,245.);a=newnode('a','ads',235.,0.,cap=500.,drykg=.025,la=.01);exchange(g,[a],1.)
            elif flag=='pure-brine':newnode('x','brine',270.,.12,0.,cap=3000.)
            elif flag=='high-molality':newnode('x','brine',273.,.12,.04,cap=3000.)
            elif flag=='empty-gas':Gas.new(2.,0.,0.,0.,245.).state()
            else:
                g=Gas.new(1e-5,600.,0.,0.,260.);a=newnode('x','brine',273.8,.12,.004,0.,cap=3000.,lc=.1);old=(g.n,g.w,g.E,a.n,a.w,a.E)
                try:exchange(g,[a],20.)
                except ValueError:
                    assert old==(g.n,g.w,g.E,a.n,a.w,a.E);raise
        except ValueError:rejected.append(flag)
    assert len(rejected)==5
    config_reject=[]
    for key in ('split','mode','dt','seconds','duplicate','slab-dt'):
        g,ns=scenario(10.,'slab' if key=='slab-dt' else 'normal');args=dict(dt=10.,seconds=20.)
        if key=='split':args['split']='typo'
        if key=='mode':args['mode']='typo'
        if key=='dt':args['dt']=float('nan')
        if key=='seconds':args['seconds']=float('inf')
        if key=='duplicate':ns[1].name=ns[0].name
        if key=='slab-dt':args['dt']=20.
        try:run(g,ns,**args)
        except ValueError:config_reject.append(key)
    assert len(config_reject)==6
    return dict(records=count,max_independent_primitive_energy_error_J=maxprimitive,max_independent_total_residual=maxerr,max_runtime_ledger=maxledger,max_phase_crosscheck=maxphase,rejected=rejected,configuration_rejected=config_reject,return_not_respented_mol=float(-grant[1][0]),original_donor_mol=n0)
if __name__=='__main__':print(json.dumps(main(),indent=2))
