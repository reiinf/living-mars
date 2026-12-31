from model import *
import concurrent.futures
K=load('q179_q173',D/'Q-173/model.py')
R=json.load(open(D/'Q-173/results.json'));Q161=json.load(open(D/'Q-161/results.json'));mesh,z,*_=K.C.q101.inputs()
REJECT=json.load(open(D/'Q-173/verification.json'))['rejected']
def input_for(name):
 a=np.load(D/'Q-161'/(name+'.npz'));return [a[name+'_'+s] for s in ('opening','groundOpening','NOpening','UOpening')]
def main_worker(job):
 mode,key=job
 if mode=='heat':
  c=next(j for j in R['cases'] if j['key']==key);name=c['name'];cell=c['cell'];q,s,N,U=input_for(name);ng=c['initialNg'];records=K.forcing(200,c['dt'],c['day'],c['t0']);args=(q,s,N,U,ng,z[cell],mesh.xyz[cell],mesh.radius,c['alpha'],records,c['variance'],c['bins'],c['cloud']);runner=K.run
 else:
  c=next(j for j in Q161['cases'] if j['key']==key);name=c['name'];cell=c['cell'];q,s,N,U=input_for(name);ng=c['initialNg'];args=(q,s,N,U,ng,z[cell],mesh.xyz[cell],mesh.radius,c['alpha'],1200.,c['dt'],c['variance'],c['bins'],c['fall']);runner=K.B.run
 old=K.B.Q155.drag;calls=[];fail=[]
 def traced(T,P,r):
  try:d=drag(T,P,r)
  except (ValueError,ArithmeticError) as e:fail.append([T,P,r,str(e)]);raise
  calls.append([T,P,r,d['v'],d['Re'],d['Mach'],d['KnD'],d['tau'],d['Cd'],d['forceRelative'],float('domain' in d)]);return d
 try:K.B.Q155.drag=traced;A,reason=runner(*args)
 finally:K.B.Q155.drag=old
 F=A['flow'];n=A['I'].shape[-1];Call=np.array(calls).reshape(-1,11);A['calls']=Call
 result=dict(mode=mode,key=key,name=name,cell=cell,variance=c['variance'],bins=c['bins'],dt=c['dt'],alpha=c['alpha'],initialNg=ng,accepted=float(A['hist'][-1,0]),reason=reason,initialI=A['I'][0].sum(axis=1).tolist(),finalI=A['I'][-1].sum(axis=1).tolist(),initialT=A['hist'][0,1:3].tolist(),finalT=A['hist'][-1,1:3].tolist(),maxR=float(K.B.radius(A['I'][-1],A['N'][-1]).max()),groundIce=float(F[:,1+8*n:1+9*n].sum()) if len(F) else 0.,groundVap=float(F[:,-2].sum()) if len(F) else 0.,groundNAdded=float(A['Ng'][-1].sum()),maxRes=np.max(abs(A['res']),axis=0).tolist(),maxDrag=Call.max(axis=0).tolist() if len(Call) else [],newCalls=int(Call[:,-1].sum()) if len(Call) else 0,allCalls=len(Call),fail=fail)
 if mode=='heat':
  result.update(external=float(A['hist'][-1,-1]),finalTs=float(A['hist'][-1,5]),SWtau=A['M'][:,:,0,0].tolist() if len(F) else [],OLR=A['flux'][:,3].tolist() if len(F) else [])
 return mode+'_'+key,A,result
def main():
 # All 3 actual Q173 rejected cases, plus existing exact overlap; Q161 1200s size distribution two matched prior states.
 jobs=[('heat',j['key']) for j in REJECT]+[('heat','case6_dynamic_1'),('local','q126_sol_cooled_n02_1'),('local','q126_sol_cooled_n02_2')]
 A={};out=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
  for f in concurrent.futures.as_completed([pool.submit(main_worker,j) for j in jobs]):
   key,a,r=f.result();A[key]=a;out.append(r);print(key,r,flush=True)
   np.savez_compressed(P/(key+'.npz'),**a);(P/'partial.json').write_text(json.dumps(out,indent=2))
 cases=[]
 for x in REJECT:
  for c in x['cohorts']:
   d=drag(c['T'],c['P'],c['r']);cases.append(dict(key=x['key'],stage=x['stage'],**c,drag=d,full=full_mach_delta(d)))
 # Independent primary numerical continuum Table2 (Tabata/Itakura): six values only.
 Rtab=np.array([10,15,20,25,30,40]);Ctab=np.array([4.3178,3.2805,2.7240,2.3700,2.1218,1.7917]);sn=24/Rtab*(1+.15*Rtab**.687)
 tab=np.column_stack((Rtab,Ctab,sn,sn/Ctab-1))
 # Diagnostic comparator using primary numerical log-linear interpolation only bracketed in table;
 # same continuum geometry, no slip correction to reference. Not used in actual transport.
 for c in cases:
  d=c['drag'];rho=d['rho'];mu=d['mu'];r=c['r'];dia=2*r;fac=np.pi/8*rho*dia*dia
  def fn(Re):
   cd=np.exp(np.interp(np.log(Re),np.log(Rtab),np.log(Ctab)));v=Re*mu/(rho*dia);return fac*cd*v*v-d['Fg']
  if fn(10)*fn(40)<=0:
   root=brentq(fn,10,40);c['continuumTabataV']=root*mu/(rho*dia);c['continuumTabataRe']=root;c['continuumTabataRelative']=c['continuumTabataV']/d['v']-1
  else:c['continuumTabataV']=None;c['continuumTabataReason']='root not bracketed by table 10–40; no extrapolation'
 packs=[]
 for f in sorted(P.glob('*.npz')):
  assert f.stat().st_size<800000;packs.append(dict(path=f.name,bytes=f.stat().st_size,sha=B.sha(f)))
 (P/'results.json').write_text(json.dumps(dict(scope='low Mach continuum extension, research conditional only',cases=sorted(out,key=lambda a:a['mode']+'_'+a['key']),actualRejected=cases,primaryTable=tab.tolist(),packs=packs,sourceSHA={str(f.relative_to(D)):B.sha(f) for f in [D/'Q-155/model.py',D/'Q-173/model.py',D/'Q-173/verification.json',D/'Q-173/results.json',D/'Q-161/q126_sol_cooled_n02.npz',D/'Q-161/case6_dynamic.npz',P/'model.py']}),indent=2,allow_nan=False));(P/'partial.json').unlink()
if __name__=='__main__':main()
