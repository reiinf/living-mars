"""Independent acceptance-gate regression checks, including equal totals with a bad map."""
from pathlib import Path
import copy,json,numpy as np
import selection as s
P=Path(__file__).resolve().parent
checks=0
def ck(pred):
 global checks
 checks+=1;assert pred

def fake(h):
 w=np.ones(320,np.longdouble);row=np.zeros(320,np.longdouble);row[4]=100.;row[8]=100.;row[12]=3.;z=np.zeros_like(row)
 m={k:row.copy() for k in s.FIELDS};m['released']=np.column_stack((row,z));m['activated'][:]=0
 return dict(h=h,W=w,fields=m,stages=[{k:v/2 for k,v in m.items()} for _ in range(2)])
a=fake(3.125);b=fake(1.5625);p=s.compare(a,b);ck(s.evaluate(p)['accept']);ck(s.evaluate(p,False)['accept']);ck(p['arrivalMap']['cells99']==3)
x=copy.deepcopy(a);x['fields']['arrival'][4]-=50;x['fields']['arrival'][8]+=50
p=s.compare(x,b);ck(p['fields']['arrival']['relativeSigned']==0);ck(p['fields']['arrival']['relativeL1']>0);ck(not s.evaluate(p)['accept'])
x=copy.deepcopy(a);x['fields']['arrival'][12]*=1.03;p=s.compare(x,b);ck(p['fields']['arrival']['relativeL1']<.01);ck('arrival_top99_local' in s.evaluate(p)['rejectReasons']);ck(not s.evaluate(p,False)['accept'])
x=copy.deepcopy(a);x['stages'][0]['arrival'][4]-=2;x['stages'][1]['arrival'][4]+=2;p=s.compare(x,b);ck(p['fields']['arrival']['relativeL1']==0);ck(not s.evaluate(p)['accept']);ck('arrival_macro1' in s.evaluate(p)['rejectReasons'])
x=copy.deepcopy(a);x['fields']['released'][4,0]-=50;x['fields']['released'][4,1]+=50;p=s.compare(x,b);ck(p['fields']['released']['relativeSigned']==0);ck(p['fields']['released']['relativeL1']>0);ck(not s.evaluate(p)['accept']);ck(s.evaluate(p,False)['accept'])
x=copy.deepcopy(a);x['fields']['arrival'][50]=.001;p=s.compare(x,b);ck('arrival_support' in s.evaluate(p)['rejectReasons']);ck(not s.evaluate(p,False)['accept'])
ck(s.norms(np.ones(1),np.zeros(1),np.ones(1))['relativeL1'] is None);ck(s.norms(np.zeros(1),np.zeros(1),np.ones(1))['relativeL1']==0)
# Actual Q207 selection output must be replayed and compared by separate direct NumPy reductions.
R=json.loads((P/'selection.json').read_text());q201=s.D/'Q-201';last=json.loads((P/'cloud100h1p5625.json').read_text());prior=json.loads((q201/'results.json').read_text())['cases'][-1];ps=R['pairs'][-1];
for key in s.FIELDS:
 a=b=None
 for i in [1,2]:
  with np.load(q201/f"{prior['name']}-step{i}.npz") as x,np.load(P/f"{last['name']}-step{i}.npz") as y:
   w=y['area']; ax=x[key];by=y[key];a=ax if a is None else a+ax;b=by if b is None else b+by
 w=w.reshape((-1,)+(1,)*(a.ndim-1));den=float(np.sum(w*b));l1=float(np.sum(w*np.abs(a-b))); ck(abs(l1-ps['fields'][key]['absoluteL1'])<=2e-14*max(1,l1,den));
 if den>0:ck(abs(l1/den-ps['fields'][key]['relativeL1'])<1e-14)
(P/'gate-checks.json').write_text(json.dumps(dict(status='PASS',checks=checks),indent=2)+'\n');print(checks)
