from model import *
import random,json
from statistics import median
from pathlib import Path
out={}
def public():
    # standalone comparison to published Hall/Bodnar cubic, not trained on Oakes table
    def hall(t):
        x=-t
        return 1.78*x-.0442*x*x+.000557*x*x*x
    rows=[dict(t=-x,obs=y,linear=100*ice_x(-x),cubic=hall(-x)) for x,y in HOLDOUT]
    return dict(train=TRAIN,holdouts=rows,median_abs_error_linear=median(abs(r['linear']-r['obs']) for r in rows),max_error_linear=max(abs(r['linear']-r['obs']) for r in rows),median_abs_error_cubic=median(abs(r['cubic']-r['obs']) for r in rows),max_error_cubic=max(abs(r['cubic']-r['obs']) for r in rows),HH_comparison=[dict(t=t,linear=100*hh_x(t),sterner=40.36947594-14.06236722+14.60771966*t/100) for t in (-21.2,-17.6,-15,-10,-5,0)])
out['phase_evidence']=public()
# user snapshot no redistribution across sites: one accessible connected parcel and
# separate all-site-stock sensitivity under identical T; no claim geometry.
Wl=.09590901048499945; Wi=1.8861794684639102; S=.025; T=-17.604662600278544
out['olympus']={}
for key,W in (('liquid_only',Wl),('liquid_plus_all_ice',Wl+Wi)):
    b=Stand(W,S,1000.)
    a=b.point(T)
    out['olympus'][key]=dict(initial_liquid_water=Wl,initial_ice_if_included=Wi if key!='liquid_only' else 0,initial_salt=S,initial_liquid_wt_pct=100*S/(Wl+S),state=a,delta_liquid_water=a['liquid_water']-Wl,conditional=True)
# Sensitivity from observed holdout spread, not a confidence interval. Hall/Bodnar cubic is the prior phase input.
x=ice_x(T); xp=(1.78*(-T)-.0442*T*T+.000557*(-T)**3)/100
out['olympus']['liquidus_sensitivity']={'oakes_x':x,'hall_bodnar_x':xp,'water_delta_Hall_kg':S*(1-xp)/xp-Wl,
    'water_delta_Oakes_plus_minus_0p07wt_kg':[S*(1-(x+d))/(x+d)-Wl for d in (-.0007,.0007)]}
# Pure water and dry salt limiting states; null stock and exact hydrate stoichiometry
out['limits']=[]
for W,S in ((0.,0.),(0.,.1),(.1,0.),(.1,.1/hydrate_water)):
 b=Stand(W,S,1000.)
 for t in (-30.,-21.2,-17.6,-.001):
    r=b.point(t); rr=b.solve(r['E'])
    assert abs(t-rr['t'])<1e-10
    out['limits'].append(dict(W=W,S=S,thermal=r))
b=Stand(.1,0.,1000.)
for q in (0.,.1,.5,1.):
    r=b.solve(-LF*b.W*(1-q))
    assert r['t']==0 and abs(r['liquid_water']-q*b.W)<1e-12
    out['limits'].append(dict(pure_water_plateau=q,state=r))
# ice-dilute and salt-rich cycle, finite heat bank initialized to finite allowance.
def cycle(b):
    a=b.point(-2.); bank=2e6; total=a['E']+bank; rows=[]
    for t in (-10,-17.60466,-20,-21.2,-25,-30,-25,-21.2,-20,-17.60466,-10,-2):
        end=b.point(t);q=end['E']-a['E'];bank-=q
        assert 0<=bank<=4e6
        check=b.solve(end['E'])
        rows.append(dict(**end,heat_J=q,bank_J=bank,ledger_J=end['E']+bank-total,solve_t=check['t']))
        a=end
    return rows
# several phase mixtures and hydration heat sensitivities
out['cycles']={}
for W,S in ((1.,.05),(1.,.3),(.5,.4),(.02,.2),(0.,.1),(1.,0.)):
  for Hh in (-1800.,-730.):
    b=Stand(W,S,3000.,Hh=Hh)
    out['cycles'][str((W,S,Hh))]=cycle(b)
# independent latent plateau mass/energy oracle at exact eutectic composition and salt-rich mixture
out['plateau']=[]
for W,S in ((.768,.232),(1.,.03),(.5,.4),(.2,.8)):
 b=Stand(W,S,3000.)
 a,c=b.solid(),b.high(TE); E0,E1=b.energy(TE,a),b.energy(TE,c)
 for f in (0.,.123,.5,.807,1.):
    r=b.solve(E0+f*(E1-E0))
    out['plateau'].append(dict(W=W,S=S,f=f,Elo=E0,Ehi=E1,state=r))
# independent phase species and enthalpy oracle, reference shifts, random temperatures and fixed E plateau states
rng=random.Random(4601); worst=[0.]*7; branches={}; n=0
for j in range(500):
 W,S=10**rng.uniform(-4,1),10**rng.uniform(-4,1)
 b=Stand(W,S,10**rng.uniform(1,5),Hs=rng.uniform(-70000,70000),Hh=rng.uniform(-1800,-660),Cph=rng.uniform(109,137))
 T=rng.uniform(-34.,-.01)
 r=b.point(T)
 ph=Phases(*(r[k] for k in ('liquid_water','dissolved_salt','ice','hh_salt','hh_water','halite')))
 nH=ph.hh_salt/.05844277
 ref=(b.C+4180*ph.liquid_water+2100*ph.ice+850*(ph.dissolved_salt+ph.halite)+b.Cph*nH)*T-334000*(ph.ice+ph.hh_water)-b.Hs*(ph.halite+ph.hh_salt)+b.Hh*nH
 bg=replace(b,gaugeW=123456,gaugeS=-4312)
 x=bg.solve(r['E']+bg.gaugeW*W+bg.gaugeS*S)
 errs=(ph.ice+ph.hh_water+ph.liquid_water-W,ph.halite+ph.hh_salt+ph.dissolved_salt-S,ph.hh_water-ph.hh_salt*2*.01801528/.05844277,r['E']-ref,x['t']-T,x['liquid_water']-ph.liquid_water,x['hh_salt']-ph.hh_salt)
 worst=[max(a,abs(c)) for a,c in zip(worst,errs)]; n+=1
 branch=tuple(k for k,v in vars(ph).items() if v>1e-12);branches[str(branch)]=branches.get(str(branch),0)+1
 assert max(abs(err) for err in errs)<1e-6
out['random_oracle']=dict(cases=n,worst=worst,branches=branches)
out['rejected']=[]
for name,fn in [('negative_stock',lambda:Stand(-1,1,1).point(-5)),('invalid_Hs',lambda:Stand(1,1,1,Hs=1e9).point(-5)),('invalid_Hh',lambda:Stand(1,1,1,Hh=1e9).point(-5)),('temperature',lambda:Stand(1,1,1).point(-40)),('energy',lambda:Stand(1,1,1).solve(1e9))]:
 try:fn()
 except ValueError as ex:out['rejected'].append([name,str(ex)])
 else:raise AssertionError(name)
print(json.dumps(out,indent=2,sort_keys=True))
