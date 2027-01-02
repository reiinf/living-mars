import importlib.util,sys,pathlib,math,hashlib,json,numpy as np
sys.dont_write_bytecode=True
f=pathlib.Path(__file__).resolve().parent.parent/'Q-290'/'model.py';spec=importlib.util.spec_from_file_location('q291_heat',f);q=importlib.util.module_from_spec(spec);sys.modules[spec.name]=q;spec.loader.exec_module(q)
count=0;worstT=0.;worstE=0.;cases=0
def ck(v,m):
 global count
 if not np.all(v):raise AssertionError(m)
 count+=np.size(v)
for n in [5,10,20]:
 for ns in [0,1,3]:
  for dt in [1.,1200.,88775.]:
   for hot in [False,True]:
    C=np.linspace(35000.,90000.,n);K=np.geomspace(.01,.3,n);td=np.linspace(180.,250.,n) if hot else np.linspace(240.,190.,n);ts0=200. if hot else 260.;sourceT=np.linspace(290.,300.,ns) if hot else np.linspace(170.,185.,ns)
    src={'cap':np.linspace(8000.,25000.,ns),'index':n//2,'connect':.4,'internal':.22};H=q.q164.CS*ts0;out=q.thermal(H,0.,td,C,K,sourceT,src,dt)
    capacities=np.r_[q.q164.CS,C,src['cap']];old=np.r_[ts0,td,sourceT];edges=[(0,1,K[0])]+[(j+1,j+2,K[j+1]) for j in range(n-1)]
    if ns:edges.extend([(src['index']+1,n+1,src['connect'])]+[(j+1,j+2,src['internal']) for j in range(n,n+ns-1)])
    M=np.diag(capacities/dt)
    for i,j,c in edges:M[i,i]+=c;M[j,j]+=c;M[i,j]-=c;M[j,i]-=c
    ref=np.linalg.solve(M,capacities*old/dt);actual=np.r_[out['H']/q.q164.CS,out['TD'],out['Tsrc']]
    err=np.max(abs(actual-ref));worstT=max(worstT,float(err));ck(err<2e-8,'exact coupled linear network')
    ck(np.all(actual>=min(old)-1e-10)&np.all(actual<=max(old)+1e-10),'no new max/min from finite conduction')
    bal=float(capacities@(actual-old));worstE=max(worstE,abs(bal));ck(abs(bal)<3e-5,'closed energy')
    if ns:ck(abs(out['sourceDelivery']-(src['cap']@(sourceT-out['Tsrc'])))<3e-5,'finite source debit')
    cases+=1
print(json.dumps({'status':'PASS','checks':count,'cases':cases,'maxTemperatureOracleErrorK':worstT,'maxClosedEnergyResidualJm2':worstE,'modelSHA':hashlib.sha256(f.read_bytes()).hexdigest(),'scope':'independent fully augmented dry linear thermal network only, not phase/radiation or field calibration'}))
