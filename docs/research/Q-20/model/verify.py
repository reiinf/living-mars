"""Clean offline regression + derived artifact check. No network, no writes, no world import."""
import json,sys,unittest,math
from pathlib import Path
import fit,cross,dynamics,test_ice_front
def same(a,b,where='root'):
    if isinstance(a,dict):
        assert isinstance(b,dict) and set(a)==set(b),where
        for k in a:same(a[k],b[k],where+'/'+str(k))
    elif isinstance(a,(list,tuple)):
        assert isinstance(b,(list,tuple)) and len(a)==len(b),where
        for k,(x,y) in enumerate(zip(a,b)):same(x,y,where+'/'+str(k))
    elif isinstance(a,(float,int)) and not isinstance(a,bool):assert math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-12),(where,a,b)
    else:assert a==b,(where,a,b)
def run(obs=None):
    p=Path(__file__).parent
    o=Path(obs) if obs else p.parent/'observations'
    for name in ['hudson-runs.csv','hudson-curve.csv','chevrier-clay-runs.csv','chevrier-jsc-fig3.csv']:
        assert (o/name).is_file(),f'needs original sibling fixture: {o/name}'
    suite=unittest.defaultTestLoader.loadTestsFromModule(test_ice_front)
    r=unittest.TextTestRunner(verbosity=1).run(suite);assert r.wasSuccessful()
    results=[('dynamics-results.json',dynamics.examples()),('chamber-results.json',fit.make(o/'hudson-runs.csv')),('external-results.json',cross.cross(o))]
    for name,computed in results:same(json.loads((p/name).read_text()),computed,name)
    s=results[1][1]['gradient_and_resistance_sensitivity'][0];ms=s['models']
    assert [ms[fit.MOL[-1]]['score'][s]['n'] for s in ('dev','test_pressure','test_chamber','test_temperature_chamber')]==[34,7,2,5]
    assert len({r['run'] for r in s['runs']})==48
    for m in ms.values():
        assert m['score']['test_pressure']['families']==['pressure_2917','pressure_5880']
        assert m['score']['test_temperature_chamber']['families']==['cold_CO2_600']
    for case in results[2][1]['clay_condition_variants']:
        assert case['n_dev']==17 and case['n_held']==13
    print(f'PASS: {r.testsRun} numerical tests + three reproducible products; 34/7/2/5 held-out split and 17/13 clay split verified.')
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else None)
