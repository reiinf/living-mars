# Independent certificate and normalized-composition re-solve; no imports from Q297 solver.
import json,gzip,hashlib,pathlib,numpy as np
from scipy.optimize import linprog
p=pathlib.Path('docs/research/Q-297'); I=json.loads((p/'inputs.json').read_text()); f=p/'results.json.gz'; J=json.loads(gzip.decompress(f.read_bytes()) if f.exists() else (p/'results.json').read_bytes()); ledger=p.parent/'Q-262/oxygen-ledger.csv'
assert J['inputSHA']==hashlib.sha256((p/'inputs.json').read_bytes()).hexdigest() and J['Q262SHA']==hashlib.sha256(ledger.read_bytes()).hexdigest()
e=np.eye(8);ones=e.sum(0);groups=[e[0],e[1],e[2],e[3]+e[4],e[5],e[6],e[7]];fe3=e[4:].sum(0);fe2=ones-fe3;M=.0319988;Fe=.055845;O=.0159994
objectives={'allFeII':fe2,'silicate':e[0]+e[1],'olivine':e[0],'pyroxene':e[1],'nonSilicate':e[2]+e[3],'magnetiteII':e[3]}
certs=endpoints=0;worst=worst_norm=0
for sample,inv in zip(I['aggregate']+I['individual'],J['inventory'],strict=True):
 assert sample['name']==inv['name'];individual=inv['individual']
 for scope,env in inv['envelopes'].items():
  # Independently solve the reported composition polytope after separating oxide mass.
  A,b=np.array(env['A']),np.array(env['b']);Af=A[:-2];assert np.all(b[:-2]==0)
  for name,objective in objectives.items():
   for endpoint,sign in [('min',1),('max',-1)]:
    z=env['bounds'][name][endpoint];x,y=np.array(z['primal']),np.array(z['dual']);c=sign*objective
    er=max(float(np.max(A@x-b)),float(-np.min(x)),float(np.max(y)),float(-np.min(c-A.T@y)),float(abs(c@x-y@b)),float(abs(z['capacity']-objective@x*M/4)));assert er<1e-8;certs+=1;worst=max(worst,er)
    if name=='allFeII':
     r=linprog(sign*fe2,A_ub=Af,b_ub=np.zeros(len(Af)),A_eq=[ones],b_eq=[1.],bounds=(0,None),method='highs-ipm');assert r.success
     f2=fe2@r.x;wt=b[-2] if endpoint=='max' else -b[-1];cap=wt/(Fe+O if individual else Fe+O*(1+0.5*(1-f2)))*f2*M/4
     err=abs(cap-z['capacity']);assert err<1e-9;worst_norm=max(worst_norm,err);endpoints+=1
assert certs==456 and endpoints==76
print(json.dumps({'status':'PASS','certificates':certs,'independentNormalizedEndpoints':endpoints,'maxCertificateResidual':worst,'maxNormalizedDifferenceKgPerKg':worst_norm},indent=2))
