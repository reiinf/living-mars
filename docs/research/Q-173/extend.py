"""Complete added held-out upper cohorts from exact same run grid; preserve old finished cases."""
from run import *
if __name__=='__main__':
 R0=json.load(open(P/'results.json'));old={r['key'] for r in R0['cases']};new=[job for job in jobs if job[0]+'_'+str(job[3]) not in old];arr={};res=R0['cases']
 with concurrent.futures.ProcessPoolExecutor(max_workers=2) as pool:
  for f in concurrent.futures.as_completed([pool.submit(worker,j) for j in new]):
   key,a,r=f.result();arr[key]=a;res.append(r);print(key,r,flush=True)
 for name in sorted(set(j[0] for j in new)):
  path=P/(name+'.npz');existing=dict(np.load(path)) if path.exists() else {};keys=[k for k in arr if k.startswith(name+'_')];existing.update({k+'_'+v:x for k in keys for v,x in arr[k].items()});np.savez_compressed(path,**existing);assert path.stat().st_size<800000
 R0['cases']=sorted(res,key=lambda r:r['key']);R0['packs']=[dict(path=f.name,bytes=f.stat().st_size,sha=O.O.sha(f)) for f in sorted(P.glob('*.npz'))];R0['sourceSHA']['Q-161/case6_dynamic.npz']=O.O.sha(D/'Q-161/case6_dynamic.npz');(P/'results.json').write_text(json.dumps(R0,indent=2,allow_nan=False))
