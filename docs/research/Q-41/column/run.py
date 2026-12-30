"""Finite conditional 1-sol source, no observed site fitting or prediction."""
import json
from model import *
def case(dt,p=p_default,k=3e-7,settle=1e-5,seconds=SOL,cfg=None):
    q,s=initial(636/p.g,190,.05,.05,195,.03,Cd=2e5,Td=200,p=p)
    return run(q,s,p,seconds,dt,settle=settle,k=k,cfg=cfg,lat=45)
if __name__=='__main__':
    out={}
    for dt in (120,60,30):
        r=case(dt);out[str(dt)]=r
        print(dt,r['ledger'],r['maxres'])
    # closed material exchange controls still with identical radiation; compare ice retained in air.
    out['no_sedimentation']=case(120,settle=0.)
    out['no_surface_exchange']=case(120,k=0.)
    # Full radiation+moist source gauge check at 1800s, not just transfer kernel.
    a=case(120,seconds=1800.)
    b=case(120,p=replace(p_default,href=8e5),seconds=1800.)
    va=a['history'][-1];vb=b['history'][-1]
    out['gauge_1800']={x:abs(va[x]-vb[x]) for x in ('surface','atmosphere','vapor','ice','surface_ice','pv')}
    assert max(out['gauge_1800'].values())<1e-8
    for name,r in out.items():
        if name=='gauge_1800':continue
        assert r['maxres']['water']<1e-10 and r['maxres']['dry']<1e-9 and r['maxres']['energy']<1e-6
        assert r['clamped']==0
    assert out['no_sedimentation']['ledger']['settled']==0
    assert out['no_surface_exchange']['ledger']['deposited']==out['no_surface_exchange']['ledger']['sublimed']==0
    (HERE/'results.json').write_text(json.dumps(out,indent=2)+'\n')
