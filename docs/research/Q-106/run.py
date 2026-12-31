"""Re-run all archived Q100 cases with exact memo, and matched triplicates."""
import hashlib, json, statistics, time, random
from pathlib import Path
import numpy as np
import cache as c
from cache import qrun
HERE=Path(__file__).resolve().parent
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
D=json.loads((c.Q100/'results.json').read_text());R=D['cases']
FIELDS=('W','L','I','V','T','E','C','Vg','Md')
def bytes_equal(a,b):
    return a.shape==b.shape and a.dtype==b.dtype and np.ascontiguousarray(a).tobytes()==np.ascontiguousarray(b).tobytes()
def execute(v,method,retain=True):
    args=(v['dx'],v['factor'],v['cut'],v['mode'],v['dt'],v['adaptive'],v['threshold'],v['adapt_dt'])
    st=time.process_time();wt=time.perf_counter()
    if method=='exact':
        with c.exact_memo() as memo:
            mesh,f,r=qrun.case(*args,retain_raw=retain)
        counts=memo.stats()
    else:
        mesh,f,r=qrun.case(*args,retain_raw=retain)
        counts=None
    cpu=time.process_time()-st;wall=time.perf_counter()-wt
    return mesh,f,r,dict(cpu_s=cpu,wall_s=wall,solver_cpu_s=r['CPU_s'],memo=counts)
def restored(name,mesh,f,r,v,archive,raw,retain):
    assert set(f)==set(FIELDS)
    for k in FIELDS:assert bytes_equal(f[k],archive[name+'_'+k]),(name,k)
    for k,a in [('mapping',mesh.mapping),('rect',mesh.rect),('edges',np.array(mesh.edges,float))]:
        assert bytes_equal(a,archive[name+'_'+k]),(name,k)
    for k in ('rows','events','regrids','max_error','initial','face_visits','phase_calls','steps','field_sha'):
        assert r[k]==v[k],(name,k)
    if retain:
        assert len(r['remap_raw'])==len(v['regrids'])
        for j,s in enumerate(r['remap_raw']):
            for k,a in s.items():assert bytes_equal(a,raw[f'{name}_{j}_{k}']),(name,j,k)
def main():
    archive=np.load(c.Q100/'reference.npz');raw=np.load(c.Q100/'remap-reference.npz')
    out={};arrays={};remaps={}
    for name,v in R.items():
        mesh,f,r,measurement=execute(v,'exact')
        restored(name,mesh,f,r,v,archive,raw,True)
        M=measurement['memo'];assert sum(M[k]['calls'] for k in ('thermal','air'))==v['phase_calls']
        out[name]=dict(**measurement,mesh_cells=len(mesh.area),phase_calls=v['phase_calls'],face_visits=v['face_visits'],rows=r['rows'],events=r['events'],regrids=r['regrids'],field_sha=r['field_sha'],max_error=r['max_error'],initial=r['initial'])
        arrays.update({name+'_'+k:a for k,a in f.items()})
        arrays.update({name+'_mapping':mesh.mapping,name+'_rect':mesh.rect,name+'_edges':np.array(mesh.edges,float)})
        for j,s in enumerate(r['remap_raw']):remaps.update({f'{name}_{j}_{k}':a for k,a in s.items()})
    file=HERE/'reference.npz';remap=HERE/'remap-reference.npz'
    np.savez_compressed(file,**arrays);np.savez_compressed(remap,**remaps)
    assert max(file.stat().st_size,remap.stat().st_size)<800000
    summary=dict(cases=out,Q100_archive_hashes={n:sha(c.Q100/n) for n in ('model.py','run.py','results.json','reference.npz','remap-reference.npz')},dependency_hashes=D['inputs'],reference_sha=sha(file),remap_reference_sha=sha(remap))
    (HERE/'results.json').write_text(json.dumps(summary,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n')
    print('All archive parity saved',len(R),len(arrays),len(remaps),flush=True)
    # Interleave matched baseline and memoized cases, deterministic opposite order
    # every other repetition; native operator already loaded above.
    names=[k for k in R if k.endswith('_adaptive')]
    bench={k:{'direct':[],'exact':[]}for k in names}
    rng=random.Random(106)
    for j in range(3):
        shuffled=names.copy();rng.shuffle(shuffled)
        for i,k in enumerate(shuffled):
            methods=['direct','exact'] if (j+i)%2==0 else ['exact','direct']
            for meth in methods:
                with __import__('contextlib').redirect_stdout(__import__('io').StringIO()):
                    mesh,f,r,b=execute(R[k],meth,False)
                restored(k,mesh,f,r,R[k],archive,raw,False)
                bench[k][meth].append(b)
            print('PAIR',j,k,*[round(bench[k][m][-1]['cpu_s'],4)for m in ('direct','exact')],flush=True)
    med={}
    for k,methods in bench.items():
        med[k]={s:{n:statistics.median(v[n]for v in measurements) for n in ('cpu_s','solver_cpu_s','wall_s')}for s,measurements in methods.items()}
        med[k]['exact_direct_cpu_ratio']=med[k]['exact']['cpu_s']/med[k]['direct']['cpu_s']
        med[k]['exact_direct_wall_ratio']=med[k]['exact']['wall_s']/med[k]['direct']['wall_s']
    (HERE/'benchmark.json').write_text(json.dumps(dict(repeats=3,measured=bench,median=med,results_sha=sha(HERE/'results.json'),cache_sha=sha(HERE/'cache.py')),indent=2,sort_keys=True,allow_nan=False)+'\n')
    print('MEDIANS',med,flush=True)
if __name__=='__main__':main()
