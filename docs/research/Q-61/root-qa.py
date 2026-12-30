"""Independent coordinator replay of the actual terrain operator at held-out temperatures."""
import importlib.util,sys,numpy as np,json
from pathlib import Path
P=Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q61root',P/'verify.py')
m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m)
mesh=m.q37.Mesh(2,m.R)
arr=np.load(P.parent/'Q-59/terrain-320.npz')
results=[]
for i,c in enumerate(m.j59['sourceGrid']):
 T=c['TK'];H=c['Hm'];p0=c['referenceSeaLevelPa'];d=arr['dryMassKgM2'][i];z=-H*np.log(m.g*d/p0)
 assert abs(mesh.area@d/m.M-1)<2e-15
 q=m.q37.state(d,T,mesh,m.p,z=z)
 out,info=m.actual(q,z,mesh,3600.)
 rec=m.metrics(q,out,z,mesh)
 assert rec['rmsWindMps']<1e-10 and rec['maxTemperatureChangeK']<1e-9 and abs(info['mass_relative'])<1e-13 and abs(info['energy_relative_residual'])<1e-12
 results.append(dict(TK=T,**rec,massRelative=info['mass_relative'],energyRelative=info['energy_relative_residual'],axialBudget=info['independent_axial_budget']))
print(json.dumps(results,indent=2,allow_nan=False))
