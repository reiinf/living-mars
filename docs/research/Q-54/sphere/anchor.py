"""Actual Q49 low-order trace comparison (not synthetic anchor recipe)."""
from test import *
p=Parameters(Tmin=155,Tmax=310);m=Mesh(1);x,y,z=m.xyz.T;u=10*np.cross([0,0,1.],m.xyz)
for name,q in [('mixed',mixed(m,p)),('dry',state(170,210,0,0,0,m,p)),('zero_wet_dry',stable(m,p,thermo.TM+5*x,4300,250*(x>.1),u))]:
 a,b=base.run(q,m,p,600,dtmax=100);r,l=run(q,m,p,600,high=False,dtmax=100)
 record(dict(test=name,bitwise_equal=bool(np.array_equal(a,r)),max_abs=float(np.max(abs(a-r))),steps=[b['steps'],l['steps']]))
 assert np.array_equal(a,r)
