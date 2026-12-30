from model import *
import json,random
NA=6.02214076e23
A,B,C,beta=6.3313,10.1178,6.5029,114.407
cell=A*B*C*math.sin(beta*math.pi/180)*1e-30
rho_xrd=4*(phase.MW+2*phase.Mwater)/NA/cell
out={'density_evidence':dict(cell_volume_A3=cell*1e30,density_105K_XRD_kg_m3=rho_xrd,bulk_measurement_kg_m3=1610,bulk_SE_kg_m3=20)}
# molar phase stoichiometric volume difference vs dry halite + two ice waters
out['hydration_volume']=[]
for rho in (1590,1610,1630,1654):
 p=phase.Phases(0,0,0,1,phase.hydrate_water,0)
 v=volumes(p,rho);out['hydration_volume'].append(dict(rho=rho,volumes=v,delta_pct=100*v['hydration_delta']/v['unhydrated_constituent_volume']))
# Same finite stocks; controlled thermal cycle. Salty cases can precipitate hydrate above eutectic.
out['cycles']={}
for W,S,V in ((.05,.02,.0001),(.05,.03,.0001),(.05,.01,.0001),(.095909,.025,.00018)):
 for rho in (1590,1610,1654):
    b=phase.Stand(W,S,100.)
    out['cycles'][str((W,S,V,rho))]=finite_heat_plan(b,V,[-2,-10,-17.6,-21.2,-22,-30,-22,-21.2,-17.6,-10,-2],rho)
# near-neck threshold geometry/density sensitivity, 0.0553 chosen as illustrative threshold at this state,
# not calibrated to a field. Apparent open area near zero makes flow uncertain.
b=phase.Stand(.05,.02,100.);p=b.point(-17.6)
out['near_neck']=[]
for rho in (1590,1610,1654):
 v=volumes(p,rho);out['near_neck'].append(dict(rho=rho,solid_fraction=v['solid']/.0001,neck=gate(p,.0001,'neck',.0553,rho)))
# exact eutectic plateau, same fixed volume and finite gas, quantify latent heat/geometry across fractions.
pore=.0001;b=phase.Stand(.05,.02,100.);lo=b.solid();hi=b.high(phase.TE)
vg=void(hi,pore);n=10000*vg/(hyd.R*(phase.TE+273.15))
b=phase.Stand(.05,.02,100.+29*n)
E0,E1=b.energy(phase.TE,lo),b.energy(phase.TE,hi)
out['eutectic_plateau']=[]
for f in (0.,.1,.25,.5,.75,.9,1.):
 s=b.solve(E0+f*(E1-E0));v=volumes(s);vg=void(s,pore)
 out['eutectic_plateau'].append(dict(f=f,state=s,heat=E1-E0,volume=v,void=vg,p=n*hyd.R*(phase.TE+273.15)/vg,gate=gate(s,pore,'neck',.1)))
v0=out['eutectic_plateau'][0]['volume']['solid'];v1=out['eutectic_plateau'][-1]['volume']['solid']
fopen=(v0-.1*pore)/(v0-v1)
out['eutectic_plateau_summary']=dict(latent_heat_J=E1-E0,volume_change_m3=out['eutectic_plateau'][-1]['volume']['condensed']-out['eutectic_plateau'][0]['volume']['condensed'],neck_threshold_fraction=fopen,heat_until_geometric_opening_J=fopen*(E1-E0))
# independent randomized volume/phase/geometry audits and actual Q42 geometry API crosscheck.
rng=random.Random(4801);worst=[0.]*5;nd=0
for j in range(600):
 W,S=10**rng.uniform(-4,-.7),10**rng.uniform(-4,-.7);b=phase.Stand(W,S,100.)
 t=rng.uniform(-34.,-.01);p=b.phase(t);r=rng.uniform(1590,1654)
 # independent explicit sum in mL, convert back; density kg/m³ -> g/mL
 L=p.liquid_water*1000/(1000/1000)+p.dissolved_salt*1000/(2160/1000)
 I=p.ice*1000/(917/1000);H=(p.hh_salt+p.hh_water)*1000/(r/1000);S0=p.halite*1000/(2160/1000)
 v=volumes(p,r); V=2*(L+I+H+S0)/1e6
 for closure in ('ice-only','neck'):
    q=q42_ratio(p,V,closure,.1,r);expected=area(p,V,closure,.1,r)**2
    worst[0]=max(worst[0],abs(q-expected))
 worst[1]=max(worst[1],abs(v['condensed']-(L+I+H+S0)/1e6))
 worst[2]=max(worst[2],abs(v['hydrate']-H/1e6))
 # no mobile liquid or disconnected pathways => no conductivity although geometry may be open.
 assert gate(p,V,'detached',rho_hh=r,connected=False)['effective_G_ratio']==0
 if v['liquid']==0: assert gate(p,V,'detached',rho_hh=r)['effective_G_ratio']==0
 qold=gate(p,V,'ice-only',.1,r)['effective_G_ratio'];qnew=gate(p,V,'neck',.1,r)['effective_G_ratio']
 assert qnew<=qold+1e-14
 w,s=p.totals();worst[3]=max(worst[3],abs(w-W));worst[4]=max(worst[4],abs(s-S));nd+=1
out['independent_audit']=dict(cases=nd,worst=worst)
out['rejected']=[]
for name,fn in [('density',lambda:volumes(p,1000)),('overflow',lambda:void(p,1e-20)),('negative',lambda:volumes(phase.Phases(-1,0,0,0,0,0))),('invalid_geometry',lambda:gate(p,V,'neck',0)),('bank',lambda:finite_heat_plan(b,V,[-2,-34],cap=1))]:
 try:fn()
 except ValueError as ex:out['rejected'].append([name,str(ex)])
 else:raise AssertionError(name)
print(json.dumps(out,indent=2,sort_keys=True))
