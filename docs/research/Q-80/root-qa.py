"""Coordinator actual finite receiver thermal contrast on an unequal small grid."""
from model import *
import numpy as np,json
g=q48.Grid(np.array([[.4,.1,0.],[.5,.2,.05]]),np.array([[2.,1.,.8],[1.2,1.8,1.1]]),np.array([2.,1.5]),2.)
ice=q74.Ice(0,1.4,.5,2.,1200.,272.,.25)
powers=[q74.Power(0,30,20000.),q74.Power(60,90,20000.)]
out={}
for name,T,C in [('warm',280.,1000.),('cold',250.,100000.),('mixed',np.array([[280.,250.,250.],[280.,250.,250.]]),100000.)]:
 s=ThermalRouting(g,ice,T,C)
 r=s.simulate(powers,1200000.,duration_s=120.,thermal_dt_s=10.,route_dt_s=.46875,record=4)
 assert r['max_total_residual_J']<1e-5 and r['max_water_residual_kg']<1e-10
 out[name]=dict(last=r['rows'][-1],ice=r['ice'].tolist(),liquid=r['liquid'].tolist(),T=r['temperature'].tolist(),energyResidual=r['max_total_residual_J'],massResidual=r['max_water_residual_kg'])
assert out['warm']['last']['grid_ice_kg']==0
assert out['cold']['last']['grid_liquid_kg']==0 and out['cold']['last']['grid_ice_kg']>0
assert out['mixed']['last']['grid_ice_kg']>0 and out['mixed']['last']['grid_liquid_kg']>0
print(json.dumps(out,indent=2,allow_nan=False))
