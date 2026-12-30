"""Coordinator actual heldout finite carbon pair and mirror."""
import model as m,json
b=m.b; q=m.q
ratio=.18*m.b.MS
a,ga=m.make(.005,10000.,.6,.6*ratio,20.,13000.,0.,.4)
eq=b.aw(19.,.18)*b.psat(19.)
c,gc=m.make(.005,10000.,.25,.25*ratio,19.,12550.,eq,.4)
base=m.totals([a,c],[ga,gc]);e=[m.equilibrium(x,g) for x,g in [(a,ga),(c,gc)]]
ini=[x[0] for x in e];g0=[x[1] for x in e];out={}
for name,gas,liq,rev in [('cut',0,0,False),('liq',0,1,False),('both',1,1,False),('mirror',1,1,True)]:
 ns=ini[::-1] if rev else ini[:];gg=g0[::-1] if rev else g0[:];idx=(1,0) if rev else (0,1)
 ge=[b.PathEdge(*idx,count=gas)];le=[q.Liquid(*idx,count=liq)]
 mx={k:0. for k in base};water=0.;carb=0.
 for j in range(36):
  ns,gg,z=m.step(ns,gg,ge,le,5.)
  for x in z['liquid']:water+=x['water_kg'];carb+=x['aq_C_mol']
  for k,v in m.totals(ns,gg).items():mx[k]=max(mx[k],abs(v-base[k]))
 if rev:ns=ns[::-1];gg=gg[::-1]
 assert max(mx[k] for k in ('W','S','C','I_background'))<1e-12 and mx['E']<1e-6
 out[name]=dict(states=[x.state() for x in ns],gasCarbon=gg,aqCarbon=[x.D for x in ns],water=water,aqTransport=carb,ledger=mx)
assert out['cut']['water']==0 and out['both']==out['mirror']
print(json.dumps(out,indent=2,allow_nan=False))
