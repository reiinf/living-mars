"""Independent actual warm path heldout controls and mass/energy audit."""
import model as m,json
s=m.make(.005,10000.,.7,.012,19.,13000.,0.)
eq=m.aw(18.5,m.msat(18.5))*m.psat(18.5)
r=m.make(.005,10000.,0.,6e-6,18.5,12400.,.998*eq)
base=[s,r];initial=m.totals(base);out={}
for label,edges in [('closed',[]),('cut',[m.PathEdge(0,1,count=0)]),('open',[m.PathEdge(0,1)]),('mirror',[m.PathEdge(1,0)])]:
 q=base[:] if label!='mirror' else base[::-1]
 err={k:0. for k in initial}
 for k in range(60):
  q,_=m.step(q,edges,10.)
  for key,val in m.totals(q).items():err[key]=max(err[key],abs(val-initial[key]))
  assert err['W']<1e-12 and err['S']<1e-14 and err['I']<1e-12 and err['E']<1e-6
 if label=='mirror':q=q[::-1]
 out[label]=dict(receiver=q[1].state(),source=q[0].state(),maxError=err)
assert out['closed']==out['cut']
assert out['open']==out['mirror']
assert out['closed']['receiver']['w']==0
assert out['open']['receiver']['w']>0
print(json.dumps(out,indent=2,allow_nan=False))
