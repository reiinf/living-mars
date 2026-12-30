"""Coordinator independent held-out pair direction, stock and direct guards."""
import model as m,numpy as np,json
p=m.pair(3,'heldout')
q=dict(p)
for k in ('cells','area','z','xyz','dry_ref'):q[k]=p[k][::-1]
s,T,u=m.initial(p,Tlow=251.,Tup=239.,pulse=.003,layer=1)
a=m.run(p,s,T,u,2400.,100.)
b=m.run(q,s[::-1],T[::-1],-u[::-1],2400.,100.)
diff={}
for k in ('s','T','u','Pi','zi'):
 x=np.array(a['final'][k]);y=np.array(b['final'][k])[::-1]
 if k=='u':y=-y
 diff[k]=float(np.max(abs(x-y)))
 assert diff[k]<1e-8
assert a['maxwind']>1e-3 and max(a['mass_res'],a['energy_res'],a['layer_energy_res'])<1e-12
guards=0
for f in [lambda:m.initial(p,pulse=np.nan),lambda:m.initial(p,pulse=.3),lambda:m.initial(p,layer=2),lambda:m.step(s,T,u,p,0),lambda:m.step(s,T,u,p,np.nan),lambda:m.step(s,T,u,p,1e8),lambda:m.step(s,T,u,{**p,'length':-1},10),lambda:m.run(p,s,T,u,-1,10)]:
 try:f()
 except ValueError:guards+=1
 else:raise AssertionError('guard failed')
print(json.dumps(dict(cellPair=p['cells'],duration=2400,dt=100,maxWind=a['maxwind'],massResidual=a['mass_res'],energyResidual=a['energy_res'],layerEnergyResidual=a['layer_energy_res'],mirrorDifference=diff,invalidGuardsRejected=guards),indent=2,allow_nan=False))
