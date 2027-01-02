"""Refine time and space independently for seven physically distinct cases."""
import importlib.util,sys,pathlib,gzip,json,math
P=pathlib.Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('q279',P/'pore-grains.py'); m=importlib.util.module_from_spec(s);sys.modules[s.name]=m;s.loader.exec_module(m)
R={r['case']['name']:r for r in json.loads(gzip.open(P/'results.json.gz','rt').read())['rows']}
keys=['dry-k1e-06-prod1e-14','dry-k0.001-prod1e-10','dry-k0.001-prodinf','thawPlug-k0.001-prodinf','thawChannels-k0.001-prodinf','reactiveThawPlug-k0.001-prodinf','depth0.1']
out=[]
for k in keys:
    a=dict(R[k]['case']);a['Dprod']=math.inf if a['Dprod'] is None else a['Dprod']
    case=m.Case(**a)
    b=m.record(case,64,method='implicit',maxstep=.125)
    c=m.record(case,128,method='implicit',maxstep=.125)
    prev=R[k]['bound']; t=b['bound']; f=c['bound']
    item=dict(name=k,bound64dt025=prev,bound64dt0125=t,bound128dt0125=f,timeAbsError=abs(t-prev),spaceAbsError=abs(f-t),relativeSpaceError=abs(f-t)/max(f,1e-30),checks=b['checks']+c['checks'],maxRawStepResidual=max(b['stats']['maxRawUnclosedMassPerStep'],c['stats']['maxRawUnclosedMassPerStep']))
    out.append(item);print(item,flush=True)
(P/'refinement.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
