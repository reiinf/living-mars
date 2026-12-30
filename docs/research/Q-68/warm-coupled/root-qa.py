"""Independent warm liquid/gas heldout pair; same finite ledger, mirrored geometry."""
import model as m,json
b=m.b
molar=.19; ratio=molar*m.MS
a=b.make(.005,10000.,.6,ratio*.6,19.,13000.,0.)
eq=b.aw(18.,molar)*b.psat(18.)
c=b.make(.005,10000.,.03,ratio*.03,18.,12450.,eq)
ini=[a,c];base=b.totals(ini);out={}
for name,gas,liq,rev in [('closed',0,0,False),('gas',1,0,False),('liquid',0,1,False),('both',1,1,False),('mirror',1,1,True)]:
 q=ini[::-1] if rev else ini[:];idx=(1,0) if rev else (0,1)
 ge=[b.PathEdge(*idx,count=gas)];le=[m.Liquid(*idx,count=liq)]
 err={k:0. for k in base};water=0.;salt=0.
 for j in range(60):
  q,r=m.step(q,ge,le,5.)
  for x in r['liquid']:
   water+=x['water_kg'];salt+=x['salt_kg']
  for k,v in b.totals(q).items():err[k]=max(err[k],abs(v-base[k]))
 assert err['W']<1e-12 and err['S']<1e-12 and err['I']<1e-12 and err['E']<1e-6
 if rev:q=q[::-1]
 out[name]=dict(source=q[0].state(),receiver=q[1].state(),water=water,salt=salt,residual=err)
assert out['closed']['water']==out['gas']['water']==0.
assert out['liquid']['water']>out['both']['water']>0.
assert out['both']==out['mirror']
print(json.dumps(out,indent=2,allow_nan=False))
