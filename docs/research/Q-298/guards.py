"""Direct applicability rejects: no extending original hot MMS/unknown P."""
import json,numpy as np,model as x
P=x.P;scope=json.loads((P/'scope-results.json').read_text());old=scope['contact'];N=0;rows=[]
def reject(name,fn):
 global N
 try:fn()
 except ValueError as e:rows.append(dict(name=name,rejected=True,error=str(e)));N+=1
 else:raise AssertionError(name)
reject('actual Q290 air pressure 18704 Pa',lambda:x.Material(1540,old['originalPressurePa']))
reject('original source density 3000 not measured MMS packing',lambda:x.Material(3000,600.))
reject('dense batch pressure200 not measured',lambda:x.Material(1660,200.))
for rho,p in ((1540,600),(1660,400)):
 m=x.Material(rho,p)
 reject(f'original hot source {rho}',lambda:m.k(old['originalHotK']))
 reject(f'original cold dry depth {rho}',lambda:m.H(min(old['originalColdNodesK'])))
 reject(f'warm conductivity midpoint exceeds shared caloric range {rho}',lambda:m.C(m.kth))
 reject(f'lower than intersection {rho}',lambda:m.Phi(m.lo-.01))
 reject(f'higher than intersection {rho}',lambda:m.H(m.hi+.01))
 T=np.linspace(m.lo,m.hi,31);assert np.max(abs(m.invH(m.H(T))-T))<2e-10;assert np.max(abs(m.invPhi(m.Phi(T))-T))<2e-10;N+=2*len(T)
 for t in np.linspace(m.lo+.1,m.hi-.1,31):
  h=1e-4;assert abs((m.H(t+h)-m.H(t-h))/(2*h)-m.C(t))<.002;assert abs((m.Phi(t+h)-m.Phi(t-h))/(2*h)-m.k(t))<2e-9;N+=2
(P/'guard-results.json').write_text(json.dumps(dict(checks=N,rejections=rows),indent=2,allow_nan=False)+'\n');print(json.dumps(dict(checks=N,rejections=rows),indent=2))
