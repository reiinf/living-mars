import model as m,numpy as np,json,hashlib,subprocess
from scipy.io import netcdf_file
from pathlib import Path
P=m.P;Q89=m.D/'Q-89';raw=Q89/'profile.nc';bench=json.loads((Q89/'benchmark.json').read_text());sha=lambda b:hashlib.sha256(b).hexdigest();assert sha(raw.read_bytes())==bench['sourceFiles']['profile.nc']
with netcdf_file(raw,'r',mmap=False) as ff:
 profiles={v:(ff.variables['Press.'+v].data.astype(float).copy(),ff.variables['temp.'+v].data.astype(float).copy()) for v in ('6hPa','500hPa')}
mesh,z,s,T,u=m.q84.setup();factual=float((mesh.area@s[:,0])/(mesh.area@s.sum(axis=1)));x=.953;mm=x*.0440095+(1-x)*.0280134
# Integrate the supplied piecewise-linear T(p) exactly, split at chosen interface. Top vacuum extension at last T.
def collapse(p,T,f):
 pp=np.r_[0,p[::-1]];tt=np.r_[T[-1],T[::-1]];pi=p[0]*(1-f)
 def mean(lo,hi):
  grid=np.r_[lo,pp[(pp>lo)&(pp<hi)],hi];vals=np.interp(grid,pp,tt);return float(np.sum(np.diff(grid)*(vals[:-1]+vals[1:])*.5)/(hi-lo))
 return [mean(pi,p[0]),mean(0,pi)],np.array([p[0]-pi,pi])/m.G
js="import {spectralLW} from "+json.dumps((m.q89.Q13/'non-gray.mjs').resolve().as_uri())+";let a=JSON.parse(process.argv[1]);console.log(JSON.stringify(a.map(d=>{let r=spectralLW(d.Ts,d.Ta,d.pc/100,{pressureMbar:d.p/100,weights:d.w,meanMolarMass:d.mm,epsSurface:d.eps});return [r.netLWsurface,...r.netLWlayers,r.olr,r.downLW[0],r.upLW[0]]})));"
def node(spec):return np.array(json.loads(subprocess.check_output(['node','--input-type=module','-e',js,json.dumps(spec)])))
rows=[]
for j,(label,(p,T)) in enumerate(profiles.items()):
 ref=bench['profiles'][j]['reference']['dry'];row=dict(profile=label,pPa=float(p[0]),sourceOLR=ref['OLR'],sourceDown=ref['downLW'],cases=[])
 for f in (.25,.5,.75,factual):
  ta,s=collapse(p,T,f);Tm=float(s@ta/s.sum());assert abs(Tm-bench['profiles'][j]['airMassMeanTK'])<1e-10
  try:
   sf,af,o,d,u,pr=m.layers_lw([T[0]],[ta],[s],xc=x,mm=mm,eps=1.)
  except ValueError:
   assert label=='500hPa';row['cases'].append(dict(lowerFraction=f,airK=ta,status='reject outside Q13 layer midpoint pressure table'));continue
  q=dict(Ts=float(T[0]),Ta=ta,pc=float(x*p[0]),p=float(p[0]),w=(s/s.sum()).tolist(),mm=mm,eps=1.);refnode=node([q])[0];v=np.r_[sf[0],af[0],o[0],d[0],u[0]];assert np.max(abs(v-refnode))<1e-8
  row['cases'].append(dict(lowerFraction=f,airK=ta,weightedAirK=Tm,midpointPressureMbar=pr[0].tolist(),OLR=float(o[0]),down=float(d[0]),errorOLR=float(o[0]-ref['OLR']),errorDown=float(d[0]-ref['downLW']),nodeParityMax=float(np.max(abs(v-refnode)))))
 rows.append(row)
rng=np.random.default_rng(95281);n=32;Ts=rng.uniform(185,305,n);Ta=rng.uniform(155,300,(n,2));p=rng.uniform(1000,18000,n);f=rng.uniform(.2,.8,n);s=np.column_stack((p*f,p*(1-f)))/m.G;spec=[];eps=.96
sf,af,o,d,u,pr=m.layers_lw(Ts,Ta,s,eps=eps)
for i in range(n):spec.append(dict(Ts=float(Ts[i]),Ta=Ta[i].tolist(),pc=float(m.q83.XCO2*p[i]),p=float(p[i]),w=(s[i]/s[i].sum()).tolist(),mm=m.q89.MM,eps=eps))
ref=node(spec);v=np.column_stack((sf,af,o,d,u));err=float(np.max(abs(v-ref)));assert err<1e-8
# Transparent and no double-layer emission, exact passive energy.
sf,af,o,d,u,pr=m.layers_lw(Ts,Ta,s,xc=0,eps=eps);black=eps*m.q89.SIG*Ts**4;transparent=max(np.max(abs(sf+black)),np.max(abs(af)),np.max(abs(o-black)),np.max(abs(d)));assert transparent<1e-10
print(json.dumps(dict(profileSourceSha=sha(raw.read_bytes()),primaryDataDOI='10.34474/data.jmsj.21118705 CC-BY4.0, Takahashi et al. 2023; Q89 raw reused',actualGlobalLowerFraction=factual,profiles=rows,parityCases=n,parityMaxWm2=err,transparentMaxWm2=float(transparent)),indent=2,allow_nan=False))
