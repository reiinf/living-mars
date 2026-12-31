"""Continue exact Q202 accepted terminal states, no new source energy."""
from pathlib import Path
import importlib.util,sys,numpy as np,json,argparse
P=Path(__file__).resolve().parent
D=P.parent
spec=importlib.util.spec_from_file_location('q208_q202_experiment', D/'Q-202/experiment.py')
# Q202 uses a local model import; make only that path available while importing.
sys.path.insert(0,str(D/'Q-202'))
old=importlib.util.module_from_spec(spec);sys.modules[spec.name]=old;spec.loader.exec_module(old)
sys.path.pop(0)
native_opening=old.opening
SOL=old.SOL

def opening(label):
    r=json.loads((D/'Q-202'/f'results-{label}.json').read_text())
    path=D/'Q-202'/f'{label}.npz'
    assert old.sha(path)==r['archiveSHA']
    with np.load(path) as a:
        x,*_,src,meta=native_opening(r['parent'])
        Q,S,TD,y,T=[a['steps_'+k][-1].copy() for k in ('Q','S','TD','y','T')]
        rec=a['records'][-1]
        x['tstart']=float(rec[1]+rec[0]*.5)
        assert np.array_equal(old.h(TD,r['mode'])@x['Cdeep'],S[:,2])
        for k in ('cap','A','xyz','z','K','Cdeep'):
            # Stock geometry and material capacity may not change on continuation.
            expect={'cap':src['cap'],'A':x['m'].area,'xyz':x['m'].xyz,'z':x['z'],'K':x['K'],'Cdeep':x['Cdeep']}[k]
            assert np.array_equal(a[k],expect),k
        initial=float((T-src['Tref'])@src['cap'])*float(x['m'].area[0])
        assert abs(initial-r['finalRemainingRelativeJ'])<0.01
        return x,Q,S,TD,y,T,src,dict(parent=label,parentSHA=old.sha(path),checkpointIndex=len(a['records'])-1,parentSeconds=float(a['history'][-1,0]),epoch=x['tstart'])

old.opening=opening
old.P=P
def run(label,sols=20):
    cfg={'mineral':('mineral',3600.),'rad':('rad',3600.),'none':('mineral',3600.),'refined':('mineral',1800.)}
    mode,dt=cfg[label]
    r=old.run(label,label,mode,seconds=sols*SOL,dt=dt,micro=60.)
    (P/f'results-{label}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print(label,r['acceptedSeconds']/SOL,r['failure'],r['sourceNetJ'],flush=True)
    return r
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('label',choices=['mineral','rad','none','refined'])
    ap.add_argument('--sols',type=float,default=20.)
    args=ap.parse_args()
    run(args.label,args.sols)
