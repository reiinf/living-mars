"""Independent archived energy/inventory, actual Q42/phase-geometry cross-operators."""
import json,math
from pathlib import Path
from model import *
HERE=Path(__file__).parent
D=json.loads((HERE/'results.json').read_text())
geo=load('q48_sibling_geo','Q-48/phase-geometry/model.py')
N=0;worst=dict(W=0.,S=0.,E=0.,phase_energy=0.,volume=0.,pressure=0.,G=0.,q42_proposal=0.,q42_step=0.)
def test(ok):
 global N
 N+=1
 if not ok:raise AssertionError(N)
def ck(k,a,b,t):
 x=abs(a-b);worst[k]=max(worst[k],x);test(x<=t)
for name,c in D.items():
 a=c['curve']['0.0'];W0=sum(x['W'] for x in a['pores']);S0=sum(x['S'] for x in a['pores']);E0=a['totals']['combined_J']
 for t,v in c['curve'].items():
    ps=v['pores'];gs=v['gases'];ener=[]
    for i,(p,g) in enumerate(zip(ps,gs)):
        w=p['liquid_water']+p['ice']+p['hh_water'];s=p['dissolved_salt']+p['hh_salt']+p['halite']
        ck('W',w,p['W'],2e-12);ck('S',s,p['S'],2e-12)
        ck('W',p['hh_water'],p['hh_salt']*2*.01801528/.05844277,2e-12)
        # Reconstruct energy and phase-specific geometrical volume independently.
        cap=p['C']+4180*p['liquid_water']+2100*p['ice']+850*(p['dissolved_salt']+p['halite'])+p['Cph']*p['hh_salt']/.05844277
        e=cap*p['t']-334000*(p['ice']+p['hh_water'])-p['Hs']*(p['hh_salt']+p['halite'])+p['Hh']*p['hh_salt']/.05844277
        ck('phase_energy',e,p['E'],1e-7);test(abs(e-p['phase_E_check_J'])<1e-9)
        lv=p['liquid_water']/1000+p['dissolved_salt']/2160;iv=p['ice']/917;hv=(p['hh_salt']+p['hh_water'])/p['rho_hh'];sv=p['halite']/2160
        vv=lv+iv+hv+sv
        ck('volume',vv,p['v'],1e-15);ck('volume',geo.volumes(p,p['rho_hh'])['condensed'],vv,1e-15)
        vg=p['V']-vv;ck('volume',vg,p['void'],1e-15)
        test(vg>=.02*p['V']-1e-14)
        P=g['ambient_Pa'] if g['ambient_Pa'] is not None else g['n']*8.31446261815324*g['T']/vg
        ck('pressure',P,v['P_Pa'][i],1e-8)
        test(P>=p['Pc'])
        u=g['n']*g['Cv']*g['T'] if g['ambient_Pa'] is None else 0.
        ener.append(e+u-p['Pc']*lv)
        # Gas stock and adiabatic invariant, even during phase volume change.
        ck('W',g['n'],a['gases'][i]['n'],1e-14)
        if g['ambient_Pa'] is None:
            Tref=a['gases'][i]['T']*(a['pores'][i]['void']/vg)**(8.31446261815324/g['Cv'])
            ck('pressure',Tref,g['T'],1e-8)
    ck('W',sum(x['W'] for x in ps),W0,2e-12);ck('S',sum(x['S'] for x in ps),S0,2e-12)
    ck('E',sum(ener)+v['vent_work_J'],E0,2e-7)
    test(v['dissipated_J']>=0.)
    for j,e in enumerate(c['edges']):
        indices=(e['a'],e['b'])
        area_factor=[]
        for i in indices:
            p=ps[i];vv=p['ice_volume']+(p['hydrate_volume']+p['halite_volume'] if c['closure']=='all_solid' else 0.)
            area_factor.append(max(0.,1-vv/(p['V']*e['vulnerable'])))
        G=e['count']*math.pi*e['r']**4/(8*e['mu']*e['L'])*min(area_factor)**2
        ck('G',G,v['G'][j],1e-19)
# Causal controls and exact mirror.
last=lambda k:D[k]['curve'][str(D[k]['seconds'])]
for mode in ('sealed','vented'):
 test(D[mode+'_all_solid']['curve']['0.0']['G']==[0.])
 test(D[mode+'_ice_only']['curve']['0.0']['G'][0]>0.)
 test(D[mode+'_all_solid']['events']['first_liquid_transport_step_end_s']>D[mode+'_ice_only']['events']['first_liquid_transport_step_end_s'])
 test(last(mode+'_all_solid')['gross_water_kg']<last(mode+'_ice_only')['gross_water_kg'])
test(last('vented_all_solid')['gross_water_kg']>last('sealed_all_solid')['gross_water_kg'])
for k in ('zerohead_noheat','isolated_noheat','cut_conductive'):
 test(last(k)['gross_water_kg']==0.)
test(D['cut_conductive']['events']['receiver_hydrate_exhausted_s'] is not None)
test(D['isolated_noheat']['events']['receiver_eutectic_reached_s'] is None)
for a,b in zip(last('reverse')['pores'][::-1],last('ref15')['pores']):
 for k in ('W','S','E','t','v','hh_salt','ice'):
    test(abs(a[k]-b[k])<1e-8)
# Time refinement: differences in transported amount decrease; no numerical claim beyond this case.
a,b,c=[last(k)['gross_water_kg'] for k in ('ref15','ref7.5','ref3.75')]
test(abs(a-b)>abs(b-c))
# Exact Q42 supported all-liquid low-m case, imported actual proposals and whole step.
for mode in ('sealed','vented'):
 for T in (-1.,-2.,-3.):
  ns=[make(1.,.10,T,C=10000),make(.5,.05,T,C=10000)]
  ga=[gas_at(n,p,T+273.15,mode) for n,p in zip(ns,(14000.,10000.))]
  s=[n.state() for n in ns];P=pressure(ns,ga,s);tube=[Tube(0,1,.0004,.1,.004,vulnerable=.1)]
  raw=[hyd.Node(n.W,n.S,0.,n.E,n.V,n.C) for n in ns]
  old=hyd.liquid_proposals(raw,tube,P,[0.,0.],15.)
  new=proposals(ns,tube,P,s,15.)
  for x,y in zip(old,new):
   for k in ('water_kg','salt_kg','volume_m3','driving_work_J','G','Re_nominal'):
    ck('q42_proposal',x[k],y[k],1e-12)
   ck('q42_proposal',x['energy_J'],y['thermal_energy_J'],1e-9)
  no,go,_=hyd.step(raw,tube,ga,[0.,0.],15.)
  nn,gn,_=step(ns,tube,ga,15.)
  for x,y in zip(no,nn):
    ck('q42_step',x.w,y.W,1e-12);ck('q42_step',x.s,y.S,1e-12);ck('q42_step',x.E,y.E,1e-7)
# Both fully liquid, open conductance and equal pressure, no heat: true zero-gradient control.
ns=[make(1.,.10,-2.),make(.5,.05,-2.)];g=[gas_at(n,10000.,271.15,'vented') for n in ns];e=[Tube(0,1,.0004,.1,.004)]
s=[n.state() for n in ns]
test(conductance(e[0],ns,s,'all_solid')>0)
y,gy,diag=step(ns,e,g,15.)
test(diag['moves'][0]['water_kg']==0.)
test(diag['dissipated_J']==0.)
for a,b in zip(ns,y):test(abs(a.W-b.W)<1e-14 and abs(a.S-b.S)<1e-14 and abs(a.E-b.E)<1e-8)
# Reject pressure tension and phase limits rather than clip.
for bad in ('pressure','T','dt','rho'):
 try:
  if bad=='pressure':n=[make(1.,.22,-10,Pc=15000.),make(.5,.10,-23)];step(n,[Tube(0,1,.0004,.1,.004)], [Gas(0.,260.,ambient_Pa=10000.)]*2,15.)
  if bad=='T':make(1.,.22,5.)
  if bad=='dt':step(ns,tube,ga,0.)
  if bad=='rho':make(1.,.22,-10,rho_hh=1700.)
 except ValueError:test(True)
 else:test(False)
out={'checks':N,'worst':worst}
(HERE/'verification.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print(out)
