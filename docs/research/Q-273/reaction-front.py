"""Finite Fe(II) planar reaction-front sensitivity on Q262 other-gas/T path.
Not full IX: temperature and other gas stocks are prescribed, perfect absorbing front and constant D.
"""
import csv, json, math, pathlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT=pathlib.Path(__file__).resolve().parents[1]
a=list(csv.DictReader((ROOT/'Q-262/oxygen-ledger.csv').open()))
a=a[:179]
g=3.71; MW=.0319988; R=8.314462618
m0=float(a[0]['o2KgM2']); target=float(a[-1]['boundO2KgM2'])
days=np.array([float(q['day']) for q in a]); air=np.array([float(q['o2KgM2']) for q in a])
otherMass=np.array([float(q['pressure'])*100/g for q in a])-air
otherMoles=(air/MW)*(1/(np.array([float(q['ppm']) for q in a])*1e-6)-1)
temp=np.array([float(q['temp'])+273.15 for q in a])
pO2=np.array([float(q['pO2'])*100 for q in a])
S=1500*.012672652495030124
dose=float(np.trapezoid(pO2*MW/(R*temp),days*86400))
assert np.max(np.abs(g*(otherMass+air)*(air/MW)/(otherMoles+air/MW)-pO2))<1e-11
def run(f,D,depth,maxstep):
    cap=min(f*S*depth,m0)
    if f==0 or D==0 or cap==0:return {'bound':0.,'remaining':m0,'depth':0.}
    def rhs(t,y):
        m=max(0.,m0-math.sqrt(max(0.,float(y[0]))))
        if m==0.:return (0.,)
        n=m/MW
        p=g*(np.interp(t,days,otherMass)+m)*n/(np.interp(t,days,otherMoles)+n)
        c=p*MW/(R*np.interp(t,days,temp))
        return (2*f*f*S*D*c*86400,)
    def limit(t,y):return y[0]-cap**2
    limit.terminal=True;limit.direction=1
    sol=solve_ivp(rhs,[0,178],[0.],rtol=1e-9,atol=1e-15,max_step=maxstep,events=limit)
    assert sol.success
    b=min(cap,math.sqrt(max(0.,sol.y[0,-1])))
    assert 0<=b<=cap and 0<=m0-b<=m0 and abs((m0-b)+b-m0)<1e-15
    return {'bound':b,'remaining':m0-b,'depth':b/(f*S),'cap':cap,'terminalDay':float(sol.t[-1])}
rows=[];maxdelta=0
for f in [0,.01,.1,1.]:
 for D in [0.,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3]:
  for z in [.001,.01,.1,1.]:
   x=run(f,D,z,.5); y=run(f,D,z,.25)
   err=abs(x['bound']-y['bound']);maxdelta=max(maxdelta,err)
   assert err<2e-7
   rows.append(dict(f=f,D=D,depthLimit=z,**y,refinementError=err))
# Root of feedback calculation, not physical calibration. The inverse root is invariant
# in f²D only while the physical depth limit does not bind.
Dcoupled=brentq(lambda d:run(1.,d,.1,.25)['bound']-target,1e-6,1e-4,xtol=1e-14)
assert abs(run(1.,Dcoupled,.1,.125)['bound']-target)<1e-8
out={'coupledDforTarget':Dcoupled,'S':S,'m0':m0,'target':target,'prescribedDose':dose,'requiredD':{str(f):(target/(f*S))**2*S/(2*dose) for f in [1,.1,.01]},'maxRefinementDelta':maxdelta,'rows':rows}
print(json.dumps(out,indent=2))
