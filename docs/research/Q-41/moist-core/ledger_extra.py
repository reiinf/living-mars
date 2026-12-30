"""Independent held-out sharp active/frozen fronts and initial/RK phase book.
A separate seed and zero-constituent tests; no repeated equilibrium long runs.
"""
from coupled import *
import json
rng=np.random.default_rng(20270102);rows=[];worst=0.;nin=0
for k in range(10):
    m=Mesh(1 if k<6 else 2);p=Parameters(rotation=7.088e-5 if k%2 else 0.,drag=2e-5 if k%3 else 0.)
    xyz=m.xyz;s=rng.uniform(100,250,m.n);t=rng.uniform(188,220,m.n);w=s*rng.uniform(.0002,.003,m.n)
    a=rng.normal(size=3);b=rng.normal(size=3);w=np.where(xyz@a>0,w,0.)
    v=np.where(xyz@b>0,w,0.) # exact all ice or all vapour wet side
    u=rng.normal(0,12,(m.n,3));u-=np.sum(u*xyz,axis=1)[:,None]*xyz
    q=state(s,t,w,v,m,p,u);active=k%2==0
    expected_initial=phase(q,p) if active else q.copy();phase_initial=float(m.area@(expected_initial[:,6]-q[:,6]));nw=float(m.area@w)
    net=0.;n=0;initial_seen=False
    def audit(previous,old,stage1_raw,stage1,stage2_raw,final_raw,final,flux1,flux2,heat1,heat2,dt,mesh,phase0,phase1,phase2,j_source1,j_source2,drag_j1,drag_j2):
        global net,n,initial_seen
        if n==0:
            assert np.array_equal(previous,expected_initial);initial_seen=True
        # Derive phase changes from actual accepted arrays and reconstruct the
        # RK2 weight independently; compare global final vapor separately.
        dv0=old[:,6]-previous[:,6];dv1=stage1[:,6]-stage1_raw[:,6];dv2=final[:,6]-final_raw[:,6]
        net+=float(mesh.area@(dv0+.5*dv1+dv2));n+=1
        for x in (previous,old,stage1_raw,stage1,stage2_raw,final_raw,final):
            assert np.min(x[:,0]-x[:,5])>0 and np.min(x[:,5]-x[:,6])>=0 and np.min(x[:,6])>=0
    try:
        out,l=run(q,m,p,900.,active=active,on_flux=audit)
    except ZeroDonorError as e:
        # Fail-closed is allowed for arbitrary sharp input; never claim it ran.
        rows.append(dict(case=k,cells=m.n,active=active,status='zero_donor_rejected',error=str(e)));continue
    residual=float((m.area@(out[:,6]-q[:,6])-phase_initial-net)/max(1.,nw))
    phase_report=float((l['net_phase_vapour_kg']-phase_initial-net)/max(1.,nw));initial_err=float((l['initial_phase_vapour_kg']-phase_initial)/max(1.,nw))
    worst=max(worst,abs(residual),abs(phase_report),abs(initial_err));nin+=n
    assert initial_seen and abs(residual)<1e-10 and abs(phase_report)<1e-10 and abs(initial_err)<1e-10
    rows.append(dict(case=k,cells=m.n,active=active,status='pass',callbacks=n,phase_initial_kg=phase_initial,phase_actual_stages_kg=net,global_vapour_relative=residual,phase_report_relative=phase_report,phase_initial_relative=initial_err,ledger=l))
assert any(r['status']=='pass' and r['active'] for r in rows) and any(r['status']=='pass' and not r['active'] for r in rows)
print(json.dumps(dict(cases=rows,worst_phase_relative=worst,callbacks=nin,pass_count=sum(r['status']=='pass' for r in rows),rejected_count=sum(r['status']!='pass' for r in rows)),indent=2))
