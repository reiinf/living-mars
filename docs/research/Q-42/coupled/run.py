from model import *
import json

def scenario(mode='sealed',active=True,pc=True):
    # Comparison uses same inventory and geometry; only connectivity varies.
    pc0=hyd.capillary_pressure(.0005) if pc else 0.;pc1=hyd.capillary_pressure(.0003) if pc else 0.
    x=.001 if active else 0.
    ns=[make('donor',.005,1000.,.5,.025,.001,271.,13000.,1000.,200.,pc0,x,x),
        make('receiver',.005,1000.,.2,.01,.001,269.8,10000.,1000.,200.,pc1,x,x),
        make('finite atmosphere',.02,0.,0.,0.,0.,271.,11000.,1000.,200.)]
    ts=[hyd.Tube(0,1,.00025,.05,.002,count=30,K=.08)]
    ge=[] if mode=='sealed' else [GasEdge(0,2,1.e-9,mode=='vent'),GasEdge(1,2,1.e-9,mode=='vent')]
    return ns,ts,ge

def trial(mode,dt,order=('liquid','gas','phase'),seconds=600.):
    ns,ts,ge=scenario(mode);return run(ns,ts,ge,dt,seconds,order)

def controls():
    # same T, p_liquid, saline concentration; deliberately different pore volumes and stocks
    a=make('a',.005,1000.,.5,.025,.001,271.,12000.,1000.,200.,300.)
    b=make('b',.006,1000.,.2,.01,.0004,271.,12000.,1000.,200.,300.)
    equal=run([a,b],[hyd.Tube(0,1,.00025,.05,.002,count=30)], [GasEdge(0,1,1e-9)],30.,600.)
    ns,_,_=scenario('sealed',False);isolated=run(ns,[],[],30.,600.)
    # isolated gas pocket exchange with finite atmosphere, no liquid or chemistry
    g1=make('gas1',.005,0.,0.,0.,0.,271.,12000.,1000.,200.)
    g2=make('gas2',.005,0.,0.,0.,0.,271.,10000.,1000.,200.)
    gas=run([g1,g2],[],[GasEdge(0,1,1e-9)],10.,600.,indices=())
    return dict(equal=equal,isolated=isolated,gas=gas)
def piston():
    V0=.005;V1=.004;T=271.;N=.03;C=29.;out={}
    for m in (1,4,16,64,256):
        targets=[V0+(V1-V0)*i/m for i in range(1,m+1)]+[V1+(V0-V1)*i/m for i in range(1,m+1)]
        a=pressure_work_piston(V0,T,N,C,targets,100.)
        out[str(m)]=dict(compressed=a[m-1],returned=a[-1],analytic_T=T*(V0/V1)**(R/C),max_residual=max(abs(x['residual']) for x in a))
    return out

def long_trial(mode):
    ns,ts,ge=scenario(mode);dt=7.5;reason=None;elapsed=0.
    for _ in range(480):
        try:
            x,_,_=liquid_step(ns,ts,dt,(0,1));x,_,_,_=gas_interval(x,ge,dt);x,_,_,_=phase_interval(x,dt)
        except ValueError as e:
            reason=str(e);break
        ns=x;elapsed+=dt
    r=trial(mode,dt,seconds=elapsed);r['requested_seconds']=3600.;r['stop_reason']=reason;r['full_requested_horizon']=reason is None;return r
def main():
    r={m:{str(dt)+'-'+o:trial(m,dt,('liquid','gas','phase') if o=='fg' else ('phase','gas','liquid')) for dt in (30.,15.,7.5,3.75) for o in ('fg','rg')} for m in ('sealed','open','vent')}
    r['long']={m:long_trial(m) for m in ('sealed','open','vent')};r['controls']=controls();r['piston']=piston();return r
if __name__=='__main__':print(json.dumps(main(),indent=2))
