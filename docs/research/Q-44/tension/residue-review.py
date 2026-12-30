"""Independent check of sibling finite residual model; research-only."""
import importlib.util,sys,pathlib,math,json,random
HERE=pathlib.Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('q44_residue_review',HERE.parent/'residue/model.py');m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
R=8.31446261815324;R_V=m.RV
rng=random.Random(4344)
maxerr={k:0. for k in ('W','S','C','gas_pressure','Vg','E',' Henry_balance','bank','gauge_T')}
checks=0
def eq(k,a,b,tol):
 global checks
 err=abs(a-b);maxerr[k]=max(maxerr[k],err);assert err<=tol,(k,a,b,err);checks+=1
for i in range(60):
 b=m.Box(rng.uniform(.5,8),rng.uniform(1e4,5e4),rng.uniform(.005,.05),rng.uniform(0,.01),rng.uniform(0,2),rng.uniform(0,2),Hs=rng.uniform(-7e4,7e4),dense_henry_factor=rng.uniform(0,2))
 t=rng.uniform(.21,9.99)
 a=b.warm_eq(t);w=a['w'];v=a['v'];sd=a['sd'];ss=a['ss'];D=a['D'];c=a['c']
 eq('W',w+v,b.W,1e-14);eq('S',sd+ss,b.S,1e-14);eq('C',D+c,b.N,1e-14)
 Vg=b.V-w/1000-b.S/2160
 eq('Vg',Vg,a['Vg'],1e-14)
 for name,moles in [('pc',c),('pi',b.I),('pv',v*R_V/R)]:eq('gas_pressure',moles*R*(t+273.15)/Vg,a[name],1e-10)
 E=(b.cap+4180*w+850*b.S+29*(b.N+b.I)+1410*v)*t-20000*D-b.Hs*ss+(2501000-R_V*273.15)*v
 eq('E',E,a['E'],2e-8)
 # explicit finite dissolved C with conditional reference and multiplier;
 # no solid carbon, no extra volume/double cap.
 if w and c:
    molality=sd/(w*m.MW);hen=m.q42.q34.diss.henry(t+273.15,min(molality,3))
    if molality>3:hen*=1+(b.dense_henry_factor-1)*min(1,(molality-3)/3)
    eq(' Henry_balance',hen*a['pc']*w,D,1e-12)
 else:eq(' Henry_balance',0,D,1e-12)
 bank=m.ThermalBank(500000.,1000000.);c,nb,q=m.controlled(b,a,bank,2.)
 eq('bank',a['E']+bank.E,c['E']+nb.E,1e-8)
 shift=m.replace(b,gaugeW=12345,gaugeS=-23456,gaugeC=34567);u=shift.closed_warm(a['E']+shift.gaugeW*b.W+shift.gaugeS*b.S+shift.gaugeC*b.N)
 eq('gauge_T',u['t'],t,1e-9)
# Diagnostic pre-fix API counterexamples, rerun informs whether final patch rejected them.
guard={}
try:
 b=m.Box(4,40000,.02,.004,1.,1.,Hs=1e9);E=[b.warm_eq(t)['E'] for t in (4,5,10)];guard['unbounded_Hs']={'E_J':E,'nonmonotone':E[0]>E[1]<E[2]}
except ValueError as ex:guard['unbounded_Hs']={'reject':str(ex)}
try:
 b=m.Box(4,40000,.02,.004,1.,1.);a=b.warm_eq(5);bank=m.ThermalBank(-1.,1e6);_,nb,_=m.controlled(b,a,bank,4.);guard['invalid_initial_bank']={'accepted':nb.E}
except ValueError as ex:guard['invalid_initial_bank']={'reject':str(ex)}
(HERE/'residue-review.json').write_text(json.dumps(dict(checks=checks,max_errors=maxerr,guard=guard),indent=2,sort_keys=True)+'\n')
print(checks,maxerr,guard)
