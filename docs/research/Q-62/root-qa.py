"""Independent coordinator test: actual finite upward parcels and cooling at fixed mass."""
import column as c
import numpy as np,json
q,s,_=c.q55.init()
p=c.P
a=c.geometry(q,p);i0=c.inventory(q,s,p);out=[]
for mass in [0.,1.,7.5,100.]:
 r,ledger=c.pulse(q,p,mass);b=c.geometry(r,p)
 delta=c.inventory(r,s,p)-i0
 assert abs(b['Pb'][1]-a['Pb'][1]-p.g*mass)<1e-10
 assert np.max(abs(delta))<1e-5
 assert abs(sum(b['E'])-sum(r[:,4]))<1e-6
 # Independently compute interface potential term from actual geometric quantities.
 phi=b['Pb'][1]*b['z_interface']-a['Pb'][1]*a['z_interface']
 assert abs(phi-ledger['work']-ledger['mass_phi'])<1e-6
 out.append(dict(massKgM2=mass,pressureDelta=float(b['Pb'][1]-a['Pb'][1]),heightDeltaM=b['z_interface']-a['z_interface'],energyDelta=float(delta[2]),interfaceResidual=ledger['residual']))
r=q.copy();r[0,4]-=2e6;r,_=c.q55.project(r,p)
b=c.geometry(r,p);led=c.account(q,r,p)
assert b['z_interface']<a['z_interface'] and led['work']<0
assert np.max(abs(b['Pb']-a['Pb']))==0
assert abs((c.inventory(r,s,p)-i0)[2]+2e6)<1e-5
print(json.dumps(dict(pulses=out,cooling=dict(pressureDelta=(b['Pb']-a['Pb']).tolist(),heightDeltaM=b['z_interface']-a['z_interface'],upperWorkJm2=led['work'],ledgerError=led['residual'])),indent=2,allow_nan=False))
