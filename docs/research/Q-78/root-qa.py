"""Coordinator independent heldout actual sphere axial source and energy."""
import experiment as m,numpy as np,json
mesh,z,s,T,u=m.flat(2,seed=919,vel=True)
r,a,b=m.run(mesh,z,s,T,u,1200.,40.)
assert r['peakWind']>1e-4 and r['terrainTorque']==[0.,0.]
assert abs(sum(r['interfaceTorque']))<1e-8
assert abs(sum(r['angularChange']))/r['angularScale']<1e-16
assert max(r['residuals'][k] for k in ('mass','energy','layer_energy','layer_J'))<1e-12
m2,z2,s2,T2,u2=m.setup(3,Tu=278.,eps=-.002,layer=1)
h,_,_=m.run(m2,z2,s2,T2,u2,600.,25.)
assert h['peakWind']>1e-4 and max(h['residuals'][k] for k in ('mass','energy','layer_energy','layer_J'))<1e-12
assert abs(sum(h['angularChange'])-sum(h['terrainTorque']))/h['angularScale']<1e-16
zero,_,_=m.run(mesh,z,s,T,u,0.,40.)
assert zero['angularChange']==[0.,0.]
print(json.dumps(dict(flatSeed919=r,terrainUpperNegative=h,zeroTimeAccepted=True),indent=2,allow_nan=False))
