"""Independent inverse/finite phase tests; no observations used to pick parameters."""
from model import *
from scipy.optimize import bisect
rng=np.random.default_rng(7054);check=dict(cases=0,maxTf=0.,maxMass=0.,maxGas=0.,maxEnergy=0.,maxPhaseBalance=0.,minGas=1e99,negative=0,maxDerivativeRelative=0.,maxCpRelative=0.)
# Independent saturation inversion, full domain and analytic Clapeyron derivative.
for t in np.linspace(95,200,120):
 h=1e-3;numeric=RT*t*t*(log_sat(t+h)-log_sat(t-h))/(2*h);a=latent(np.asarray(t));check['maxDerivativeRelative']=max(check['maxDerivativeRelative'],float(abs(numeric-a)/a));cp=(hs(t+h)-hs(t-h))/(2*h);c=CP-derivatives(np.asarray(t))[1];check['maxCpRelative']=max(check['maxCpRelative'],float(abs(cp-c)/c));assert c>0
for k in range(160):
 n=int(rng.integers(3,14));W=rng.random(n);W/=W.sum();pf=np.exp(rng.uniform(-.7,.7,n));pf/=W@pf;b=22.;nin=30.;gas=rng.uniform(80.,200.);m=rng.uniform(0.,300.,n);m[rng.random(n)<.4]=0;old=rng.uniform(0.,300.,n);old[rng.random(n)<.4]=0;total=gas+W@m;oldgas=total-W@old
 if oldgas<=0:old*=.2;oldgas=total-W@old
 Ta=rng.uniform(155,225);C=rng.uniform(3e5,2e6,n);variable=bool(k%2);_,pc=atmos_p(gas,b,nin);T=np.asarray([bisect(lambda t:log_sat(t)-np.log(x),85.,216.58,xtol=1e-12) for x in pc*pf]);T[m==0]+=rng.uniform(1,30,(m==0).sum());Unew=C*(T-TR)+m*hs(T,variable);Ustar=Unew-(m-old)*hg(Ta)
 gas2,T2,m2,dm,rr,er=root_project(Ustar,old,Ta,C,W,pf,b,nin,total,variable)
 check['cases']+=1;check['maxTf']=max(check['maxTf'],float(np.max(abs(T2-T))));check['maxMass']=max(check['maxMass'],float(np.max(abs(m2-m))));check['maxGas']=max(check['maxGas'],abs(gas2-gas));check['maxEnergy']=max(check['maxEnergy'],er);check['maxPhaseBalance']=max(check['maxPhaseBalance'],abs(rr));check['negative']+=int((m2<0).sum());check['minGas']=min(check['minGas'],gas2)
 assert abs(gas2+W@m2-total)<1e-9 and np.min(m2)>=0 and np.max(abs(m2-m))<1e-7 and np.max(abs(T2-T))<1e-8
 # Mass/sensible exchange separately verifies gas + surface energy on projection.
 e0=W@Ustar+(oldgas+b/G)*hg(Ta);e1=W@(Ustar+dm*hg(Ta))+(gas2+b/G)*hg(Ta);assert abs(e0-e1)<1e-4
# Exact zero frost, full sublimation, cooling/return energy at finite stock.
W=np.array([.5,.5]);pf=np.array([1.,1.]);C=np.array([1e6,1e6]);m=np.zeros(2);Ta=200.;total=170.;b=22.;nin=30.;T0=np.array([175.,175.]);U=C*(T0-TR);dU=np.array([-80e6,20e6]);gas,T,m,dm,rr,er=root_project(U+dU,m,Ta,C,W,pf,b,nin,total);U2=U+dU+dm*hg(Ta);gas2,T2,m2,dm2,rr2,er2=root_project(U2-dU,m,Ta,C,W,pf,b,nin,total)
assert abs(gas2-total)<1e-9 and np.array_equal(m2,np.zeros(2)) and np.max(abs(T2-T0))<1e-9
check['reversible']={'firstGas':gas,'firstIce':m.tolist(),'returnGas':gas2,'returnIce':m2.tolist(),'returnT':T2.tolist()}
# Severe beyond domain: no hidden stock invented, no extrapolated CO2 EOS.
try:root_project(np.full(2,-1e10),np.zeros(2),Ta,C,W,pf,b,nin,total);raise AssertionError('depletion should reject')
except ValueError:check['depletionFailsClosed']=True
check['nonidealTripleWarningCp210']=float(CP-derivatives(np.asarray(210.))[1]);assert check['nonidealTripleWarningCp210']<0
try:tf(np.array([np.exp(log_sat(210.))]));raise AssertionError('warm approximation should reject')
except ValueError:check['warmFailsClosed']=True
print(json.dumps(check,indent=2));(P/'verification.json').write_text(json.dumps(check,indent=2,allow_nan=False))
