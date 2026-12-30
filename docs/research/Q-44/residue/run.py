from model import *
import json, random
def cycle(b):
    a=b.phase(8.,b.W)
    init=a.copy(); bank=ThermalBank(500000,1000000); E0=bank.E+a['E']; records=[]
    for T in (8,6,4,2,1,.2,1,2,4,6,8):
        a,bank,q=controlled(b,a,bank,T)
        records.append(dict(**a,heat_J=q,bank_J=bank.E,error_J=a['E']+bank.E-E0))
    return dict(initial=init,records=records,max_balance=max(abs(x['error_J']) for x in records))
out=dict(cycles={},closed={},cold={},heldout={})
for Hs in (0,70000,-70000):
  for hf in (0.,1.,2.):
    b=Box(4,40000,.02,.004,1.,1.,Hs=Hs,dense_henry_factor=hf)
    key=f'{Hs}/{hf}'
    out['cycles'][key]=cycle(b)
    init=b.phase(8,b.W)
    out['closed'][key]=dict(initial=init,final=b.closed_warm(init['E']))
# Independently solved saturated warm branch fixed T: with condensed water x,
# Vg=V-S/2160-x/1000; p*Vg=RV*T*(W-x). No solver output in oracle.
b=Box(4,40000,.02,.004,1.,1.)
oracles=[]
for t in (.2,1.3,2.4,4.2,5.4,6.1,8.7):
    TK=t+T0;p=.757*q42.q40.ads.supercooled(TK)
    x=(RV*TK*b.W-p*(b.V-b.S/2160))/(RV*TK-p/1000)
    x=max(0.,x)
    a=b.warm_eq(t)
    assert a['ss']>0 and abs(x-a['w'])<1e-12
    oracles.append(dict(t=t,oracle=x,actual=a['w'],abs_error=abs(x-a['w'])))
out['independent_saturated_oracle']=oracles
# Complete salt re-dissolution by transfer of a finite, warm pure-water packet.
# Conditional external inlet enthalpy: internal sensible plus one p*V term.
a=b.warm_eq(8); donor_water=.025; inlet_p=2000.; donor_U=4180*8*donor_water
actuator_U=1.; incoming=donor_U+inlet_p*donor_water/1000
assert actuator_U>=incoming-donor_U
pocket=replace(b,W=b.W+donor_water)
c=pocket.closed_warm(a['E']+incoming)
out['full_refill']=dict(before=a,after=c,inlet_water_kg=donor_water,inlet_p_Pa=inlet_p,inlet_energy_J=incoming,remaining_donor_water=0.,remaining_actuator_J=actuator_U-(incoming-donor_U),energy_error_J=a['E']+donor_U+actuator_U-c['E']-(actuator_U-(incoming-donor_U)))
assert c['ss']==0 and abs(out['full_refill']['energy_error_J'])<1e-7
# Actual Q42 overlap, no solid, warm exact state; Q42 D state obtained at our equilibrium.
b=Box(.005,1000,.1,.005,.01,.001)
for t in (5.,-2.,-5.,-8.):
    a=b.phase(t,.1)
    n=q42.Pocket('comparison',b.V,b.cap,a['w'],b.S,a['D'],a['c'],b.I,a['v'],a['E'])
    st=n.state()
    out['cold'][str(t)]=dict(ours=a,q42=st,delta=[a['t']-st['t'],a['ice']-st['ice'],a['Vg']-st['Vg'],a['E']-st['Echeck']])
# Closed, finite, imposed thermal freeze/thaw with fixed condensed water (vapor transport disabled for this separate case).
bank=ThermalBank(500000,1000000); a=b.phase(5,.1); E0=a['E']+bank.E; rows=[]
for t in (-2,-5,-8,-5,-2,5):
    a,bank,q=controlled(b,a,bank,t,condensed=.1);rows.append(dict(**a,bank_J=bank.E,heat_J=q,err=a['E']+bank.E-E0))
out['freeze_cycle']=rows
# Independent randomized primitive ledger and reference-energy gauge, multiple separate initial states.
rng=random.Random(44); errors=[0.]*6; total=0
for j in range(120):
    b=Box(rng.uniform(1,8),rng.uniform(10000,50000),rng.uniform(.01,.05),rng.uniform(.001,.012),rng.uniform(0,2),rng.uniform(.1,2),Hs=rng.uniform(-70000,70000),dense_henry_factor=rng.random()*2)
    T=rng.uniform(.25,10)
    a=b.warm_eq(T)
    bg=replace(b,gaugeW=123456,gaugeS=-4312,gaugeC=5432)
    offset=bg.gaugeW*b.W+bg.gaugeS*b.S+bg.gaugeC*b.N
    ag=bg.closed_warm(a['E']+offset)
    e=(b.cap+4180*a['liquid']+2100*a['ice']+850*b.S+29*b.N+29*b.I+1410*a['v'])*T-334000*a['ice']-20000*a['D']-b.Hs*a['ss']+(2501000-RV*T0)*a['v']
    errors=[max(x,abs(y)) for x,y in zip(errors,[a['w']+a['v']-b.W,a['sd']+a['ss']-b.S,a['D']+a['c']-b.N,a['E']-e,a['t']-ag['t'],a['w']-ag['w']])]
    total+=1
out['heldout']=dict(cases=total,max_errors=errors)
reject=[]
for name,fn in [('cold_dry',lambda:Box(1,1000,.01,.001,0,1).phase(-2,0)),('cold_concentrated',lambda:Box(1,1000,.01,.02,0,1).phase(-2,.01)),('bank',lambda:controlled(b,b.warm_eq(2),ThermalBank(0,1),10)),('invalid_Hs',lambda:Box(1,1000,.01,.001,0,1,Hs=1e9).warm_eq(5)),('invalid_bank',lambda:controlled(b,b.warm_eq(2),ThermalBank(-1,10),2)),('geometry',lambda:Box(.00001,1000,1,.1,1,1).phase(5,1))]:
    try:fn()
    except ValueError as ex:reject.append([name,str(ex)])
    else:raise AssertionError(name)
out['rejected']=reject
print(json.dumps(out,indent=2,sort_keys=True))
