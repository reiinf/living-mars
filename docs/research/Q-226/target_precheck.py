"""Independent raw target bank control may run as soon as its archived phase rows are accepted."""
from pathlib import Path
import math,json,hashlib,time
import numpy as np
from archive import *
P=Path(__file__).resolve().parent
PA=loadmod('q226_target_phase_audit',P/'phase_audit.py');v=PA.verify
def main():
    x=load(4);r,a=v.old(3);ps=v.S226.fromrows(a);old=np.load(v.Q220/r['bank']);preI,preN,stats=v.S226.remap(ps,x);q,p,delta,cor=v.S226.qcorrect(x,preI,v.S226.ground(ps,x),old['bulkDelta'])
    # Works both before and after final compaction.
    rp=P/'results.json'
    if rp.exists():
        r4=json.load(open(rp));ids,vals=next((ids,b)for (c,l),ids,b in v.stage_rows(r4)if (c,l)==(74,1))
    else:
        ii=[];vv=[];seenAfter=False
        for f in sorted(P.glob('stage4-*.npz')):
            y=np.load(f);ids=y['ids'];vals=y['vals'];b=(ids[:,0]==74)&(ids[:,1]==1)
            if np.any(b):ii.append(ids[b]);vv.append(vals[b])
            if np.any(ids[:,0]>74):seenAfter=True
        assert seenAfter and ii
        ids=np.concatenate(ii);vals=np.concatenate(vv)
    obj=PA.actual_raw(74,1,x,v.prior(a),ids,vals,q[74,1],p[74,1]);obj['bankSHA']=hashlib.sha256(ids.tobytes()+vals.tobytes()+q[74,1].tobytes()+np.asarray(p[74,1]).tobytes()).hexdigest()
    (P/'target-raw-control.json').write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');print(obj)
if __name__=='__main__':main()
