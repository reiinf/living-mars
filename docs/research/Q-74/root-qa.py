"""Coordinator actual heldout thermal/mechanical coupling and finite threshold."""
from model import *
import numpy as np,json
g=q48.Grid(np.array([[.4,.0],[.5,.1]]),np.ones((2,2))*2.,np.array([2.,2.]),2.)
ice=Ice(0,1.4,.5,2.,1200.,272.,.25)
s=MeltRouting(g,np.zeros((2,2)),ice)
powers=[Power(0,30,20000.),Power(60,90,20000.)]
out={}
for name,bank,enabled,mode in [('zero',0.,True,'dynamic'),('finite_partial',150000.,True,'dynamic'),('full',1200000.,True,'full'),('dynamic',1200000.,True,'dynamic'),('sealed',1200000.,False,'dynamic')]:
 r=s.simulate(powers,bank,duration_s=120.,thermal_dt_s=10.,route_dt_s=.46875,mode=mode,enabled=enabled,record=4)
 assert r['max_total_residual_J']<1e-5 and r['max_water_residual_kg']<1e-10
 out[name]=dict(last=r['rows'][-1],field=r['final'].tolist(),totalResidual=r['max_total_residual_J'],waterResidual=r['max_water_residual_kg'])
assert out['zero']['last']['debit_kg']==0 and out['sealed']['last']['debit_kg']==0
assert 0<out['finite_partial']['last']['debit_kg']<2
assert out['dynamic']['field']==out['full']['field']
assert out['dynamic']['last']['debit_kg']<=2
print(json.dumps(out,indent=2,allow_nan=False))
