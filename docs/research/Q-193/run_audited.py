from experiment import *
import verify as v
def audit(pre,a,L,r,z,opts,inner):
 v.macro(pre,L,r,z,opts)
 for sub in L['subs']:
  v.half(sub['pre'],sub['mid'],sub['L1'],z,opts);v.phase(sub['mid'],sub['phase'],sub['events'],z,opts,inner);v.half(sub['phase'],sub['post'],sub['L2'],z,opts)
 v.ck(dg(a)==dg(L['subs'][-1]['post']))
if __name__=='__main__':
 sel=os.environ['Q193_CASES'];out=[];metrics={}
 for spec in cases:
  if spec[0] not in sel.split(','):continue
  start=v.count;r=run(*spec,audit=audit);out.append(r);metrics[spec[0]]=dict(assertions=v.count-start,steps=r['acceptedSteps'],audit='independent audit of each actual operator at generation, full replay available')
  (P/os.environ['Q193_RESULTS']).write_text(json.dumps(dict(cases=out,modelSHA=sha(P/'model.py')),indent=2,allow_nan=False)+'\n')
  Path(os.environ['Q193_VERIFY_OUT']).write_text(json.dumps(dict(assertions=v.count,maxScaledDifference=v.worst,cases=metrics),indent=2)+'\n')
