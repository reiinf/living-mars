"""Independent Q25 trajectory oracle based on the Q24 amount-coordinate equilibrium solution.
For each transfer compare all reservoirs, paired transfers, gate and conditional target.
Use Decimal for ledger/kinetics; compute cold proportional loss as ratio moved and left.
Usage: python path-oracle.py probes.ndjson /path/to/published-IX/docs/research/Q-24/review
"""
import json,sys,math,pathlib,hashlib
from decimal import Decimal as D,getcontext
getcontext().prec=60
sys.path.insert(0,sys.argv[2])
from independent import psolve
import importlib.util
sp=importlib.util.spec_from_file_location("warm_source",pathlib.Path(sys.argv[2])/"verify-export.py")
mod=importlib.util.module_from_spec(sp);sp.loader.exec_module(mod);all_k=mod.all_k
def d(x):return D(str(x))
Z=D(0); O=D(1)
keys=['gasCO2Mol','activeDICMol','unresolvedWetMol','unresolvedNonliquidMol','exportedCO2Mol','otherDryMol']
kT=['warmUptakeMol','warmOutgasMol','coldRejectMol','coldIsolateMol','reaccessMol','exportMol']
# independent gating, including Millero's reported disjoint pure-water/NaCl support

def phase(r):
    W=r['packet']['waterKg']; t=r['groundC'];m=r['saltMolal']
    if W==0:return 'dry'
    if W<1e-6:return 'trace'
    return 'warm' if 0<=t<=50 and (m==0 or .1<=m<=3) else 'unresolved-wet'

def check_case(c):
    rows=c['rows'];observed=c['actual'];assert len(rows)==len(observed);opt=c['options'];g=d(rows[0]['packet']['gasCO2Mol']);u=d(opt.get('initialWetMol',0));x=d(opt.get('initialNonliquidMol',0));B=d(rows[0]['packet']['nonCO2DryMol']);E=Z;CM=g+u+x
    ret=d(opt.get('retention',0));vent=d(opt.get('selectiveVent',0));access=opt.get('reaccess','warm');loss=opt.get('loss','closure');xi=opt.get('exposurePerDay','eq'); maxerr={k:0. for k in keys+kT+['targetDICMol','pHm','carbonClosure']};q4={p:0 for p in ['dry','trace','warm','unresolved-wet']};cnt=0
    def compare(k,expected,actual):
        if expected is None: assert actual is None,(c['id'],k,actual);return
        assert actual is not None,(c['id'],k,expected)
        err=abs(float(expected)-actual);maxerr[k]=max(maxerr[k],err)
        assert err<=3e-11*max(1.,abs(float(expected))), (c['id'],k,expected,actual)
    for i,(r,a) in enumerate(zip(rows,observed)):
        f=phase(r);q4[f]+=1;W=d(r['packet']['waterKg']);tr={k:Z for k in kT};target=None;pH=None
        if i:
            if f=='warm':
                available=g+u+(x if access=='warm' else Z)
                if access=='warm': tr['reaccessMol']=x;u+=x;x=Z
                k=all_k(r['groundC'],r['saltMolal']);q=dict(waterKg=float(W),pressureAtm=r['packet']['pressureAtm'],gasCO2Mol=float(g),liquidCarbonMol=float(u),nonCO2DryMol=float(B),waterVaporMol=r['packet']['waterVaporMol']);v=psolve(q,k);target=d(v['aqMol']);cnt+=1
                F=O if xi=='eq' else O-(-d(xi)*(d(r['age'])-d(rows[i-1]['age']))).exp()
                u1=(O-F)*u+F*target;delta=u1-u
                tr['warmUptakeMol']=max(Z,delta);tr['warmOutgasMol']=max(Z,-delta);out=vent*tr['warmOutgasMol'];E+=out;tr['exportMol']=out;g=available-u1-out;u=u1
                if F==O and vent==0 and x==0:pH=v['pHm']
            else:
                before=u;prevW=d(rows[i-1]['packet']['waterKg'])
                if W==0:u=Z
                elif loss=='pro-rata' and prevW>W:u=before*W/prevW
                toss=before-u;X=toss*ret;Y=toss-X;out=Y*vent;x+=X;g+=Y-out;E+=out;tr['coldRejectMol']=Y;tr['coldIsolateMol']=X;tr['exportMol']=out
        vals=dict(zip(keys,[g,u if f=='warm' else Z,Z if f=='warm' else u,x,E,B])); assert a['phase']==f and a['age']==r['age'] and a['waterKg']==r['packet']['waterKg'],(c['id'],r['age'],a['phase'],f)
        for k,v in vals.items():compare(k,v,a[k]);assert a[k]>=0,(c['id'],k,a[k])
        for k,v in tr.items():compare(k,v,a['transfer'][k])
        compare('pHm',pH,a['pHm']);compare('targetDICMol',target,a['targetDICMol']);compare('carbonClosure',Z,a['carbonClosureMol']);assert abs(sum(vals[k] for k in keys[:-1])-CM)<D('1e-50')
        assert abs(a['totalInitialCMol']-float(CM))<3e-12 and a['totalInitialOtherDryMol']==float(B)
    return {'steps':len(rows),'equilibriumSolves':cnt,'maxError':maxerr,'phases':q4,'final':{k:observed[-1][k] for k in keys},'initialTotal':float(CM)}
if __name__=='__main__':
    cases={}; maxerr={}; phases={};N=0;S=0
    for line in open(sys.argv[1]):
        c=json.loads(line);v=check_case(c);cases[c['id']]=v;N+=v['steps'];S+=v['equilibriumSolves'];
        for k,x in v['maxError'].items():maxerr[k]=max(maxerr.get(k,0),x)
        for k,x in v['phases'].items():phases[k]=phases.get(k,0)+x
    print(json.dumps({'scope':'independent semantic+Q24 amount-coordinate oracle, no qualified cold speciation or inferred physical retention','cases':len(cases),'rows':N,'warmTargets':S,'maxError':maxerr,'phases':phases,'native':{k:v for k,v in cases.items() if k.startswith('native')},'q24OracleSHA256':hashlib.sha256((pathlib.Path(sys.argv[2])/'independent.py').read_bytes()).hexdigest(),'q24SourcesSHA256':hashlib.sha256((pathlib.Path(sys.argv[2])/'verify-export.py').read_bytes()).hexdigest()},indent=2))
