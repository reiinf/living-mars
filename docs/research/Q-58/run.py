"""Reproduce archive benchmark, exact input/checkpoint hashes, adaptive alternative."""
from model import *
import json,sys
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def compare(r,x):
    final=r.pop('final');ref=x['final'];m=x['mask'].astype(bool);v0=x['initial'];l1=float(np.abs(final-ref).sum());out=float(ref[~m].sum());change=float(np.abs(ref-v0).sum());r.update(reference_outside_m3=out,external_relative_error=(float(final[~m].sum())-out)/out if out else None,field_L1_m3=l1,field_Linf_m3=float(np.max(np.abs(final-ref))),field_L1_over_reference_change=l1/change if change else None,bitwise_exact=bool(np.array_equal(final,ref)),max_volume_residual_m3=max(abs(p['volume_residual_m3']) for p in r['rows']),max_PE_residual_J=max(abs(p['PE_residual_J']) for p in r['rows']),final_sha256=hashlib.sha256(final.astype('<f8').tobytes()).hexdigest())
    return r
EXPECTED={'valles':'e23f22dba0e9f28debb7ceefe93488459baa5c2a5c985e1d7cadbe427493b5ca','hellas':'7a87fdf8e1e603e2e9207da9699fb5d8a6009ac63a593fca249c2dcc714ebb7b'}
out={}
native()
for site in EXPECTED:
    path=HERE.parent/'Q-52'/(site+'-reference.npz');assert sha(path)==EXPECTED[site]
    with np.load(path) as x:
        g=q48.Grid(x['z'],x['area'],x['dx'],float(x['dy']));s=Solver(g,x['initial']);a=compare(s.run(mask=x['mask']),x);print(site,'fixed',a['seconds'],a['field_L1_m3'],flush=True)
        out[site]={'input_npz_sha256':sha(path),'fixed':a}
        for tol in [.025,.01]:
            b=compare(s.run(dt=60,mask=x['mask'],adaptive=True,tol=tol,min_dt=.46875),x);out[site]['adaptive_'+str(tol)]=b;print(site,'adaptive',tol,b['seconds'],b['external_relative_error'],b['field_L1_m3'],b['steps'],b['floor_exceeded'],flush=True)
        # Compare same machine actual Python fine run (not merely prior reported time).
        old=q48.evolve(q52.prune(g,x['initial'])[0],x['initial'],duration_s=3600.,dt_s=.46875,record=6,mask=x['mask']);out[site]['python_fine']={'seconds':old['seconds'],'bitwise_checkpoint':bool(np.array_equal(old['final'],x['final'])),'speedup':old['seconds']/a['seconds']}
        print(site,'python',out[site]['python_fine'],flush=True)
    (HERE/'results.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
