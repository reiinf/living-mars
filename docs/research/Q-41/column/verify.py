import json,subprocess
from math import expm1
from dataclasses import replace
from model import *
def ck(q,s,p,base,eps=1e-7):
    cur=ledger(q,s)
    assert abs(cur['water']-base['water'])<1e-11
    assert abs(cur['dry']-base['dry'])<1e-11
    assert abs(cur['energy']-base['energy'])<eps
    validate(q,s,p)
p=p_default;d=636/p.g
# Single-column shape must never silently omit additional atmospheric cells in a ledger.
q,s=initial(d,190,.05,.05,195,.03,Cd=2e5,Td=200);bad=np.vstack([q,q])
for f in (lambda:ledger(bad,s),lambda:validate(bad,s,p),lambda:transfer(bad,s,p,120,0,0),lambda:run(bad,s,p,120,120)):
    try:f()
    except ValueError as ex:assert 'single-column state shape' in str(ex)
    else:raise AssertionError('multirow local state was accepted')
# Independent settling and energy oracle: donor is equilibrium pure ice part.
q,s=initial(d,190,.05,.05,195,.03,Cd=2e5,Td=200);a=state(q,p);T=float(a[2][0]);ice=float(a[7][0]);f=ice*(-expm1(-1e-5*300));base=ledger(q,s)
qq,ss,x=transfer(q,s,p,300,0,1e-5);ck(qq,ss,p,base)
assert abs(x['settled']-f)<1e-15 and abs(ss.w-s.w-f)<1e-15
assert abs((ss.E-s.E)-f*(p.ci*T+p.href))<1e-8
# Closed no-exchange: q phase already equilibrium, exact water/energy identities.
qq,ss,x=transfer(q,s,p,0,0,0);ck(qq,ss,p,base);assert ss==s and np.array_equal(qq[:,:6],q[:,:6])
# Sign/reversal and finite donor: deposition onto colder surface, sublimation from warmer.
def one(Ts,W,w=.005):
    q,s=initial(d,205,w,w,Ts,W,Cd=0);base=ledger(q,s)
    qq,ss,x=transfer(q,s,p,120,3e-7,0);ck(qq,ss,p,base)
    return x
cold=one(180,.03);warm=one(210,.03);empty=one(210,0.)
assert cold['deposited']>0 and cold['sublimed']==0
assert warm['sublimed']>0 and warm['deposited']==0
assert empty['sublimed']==0
# Stiff finite surface overshoot rejected atomically, not a physical reversal.
q,s=initial(d,205,.005,.005,210,.3,Cd=0);old=q.copy()
try:transfer(q,s,p,120,.001,0)
except ValueError as ex:assert 'overshoot' in str(ex)
else:raise AssertionError('stiff transfer was accepted')
assert np.array_equal(q,old)
qq,ss,x=transfer(q,s,p,1,.001,0);assert x['sublimed']>0
ck(qq,ss,p,ledger(q,s))
# Exact saturated equal-temperature no-flux condition.
q,s=initial(d,190,.03,.01,190,.02,Cd=0);qeq=state(q,p)
q,s=initial(d,float(qeq[2][0]),float(qeq[4][0]),float(qeq[5][0]),float(qeq[2][0]),.02,Cd=0)
qq,ss,x=transfer(q,s,p,120,3e-7,0);assert x['deposited']+x['sublimed']<1e-14
# Gauge invariance for all water forms. Independent common enthalpy reference shift.
def gauge(p):
 q,s=initial(d,190,.05,.05,195,.03,p=p,Cd=2e5,Td=200)
 return transfer(q,s,p,120,3e-7,1e-5)
a,b,c=gauge(p);p2=replace(p,href=8e5);aa,bb,cc=gauge(p2)
assert np.max(abs(a[:,[0,5,6]]-aa[:,[0,5,6]]))<1e-12
assert abs(state(a,p)[2][0]-state(aa,p2)[2][0])<1e-10
assert abs(b.temperatures(p)[0]-bb.temperatures(p2)[0])<1e-10
assert abs((aa[0,4]-a[0,4])-p2.href*aa[0,5])<1e-7
# Transparent optical atmosphere, no sensible, no water exchange, radiating surface only.
q,s=initial(d,190,0,0,195,0,Cd=0)
r=run(q,s,p,1200,120,cfg={'sw':'q15','pcFraction':0.,'vis':0.,'solar':0.,'sensible':0.})
assert r['ledger']['incident']==0 and np.array_equal(np.array(r['q']),q)
assert r['surface']['E']<s.E and r['maxres']['energy']<1e-7
transp=r['maxres']
# Q39 actual dry spectral vertical model, same one-layer/ground, same finite input.
ref=json.loads(subprocess.check_output(['node',str(HERE/'dry-reference.mjs')],text=True))
q,s=initial(d,190,0,0,195,0,Cd=2e5,Td=200)
r=run(q,s,p,SOL,120)
ss=Surface(**r['surface']);T=ss.temperatures(p);Ta=float(state(np.array(r['q']),p)[2][0])
err=max(abs(a-b) for a,b in zip([T[0],Ta,T[1]],ref['T']))
assert err<1e-9 and r['maxres']['energy']<1e-6
out=dict(settling_oracle=f,deposition=cold['deposited'],sublimation=warm['sublimed'],empty_sublimation=empty['sublimed'],equilibrium_exchange=x['deposited']+x['sublimed'],dry_Q39_max_T_error_K=err,dry_residual=r['maxres'],transparent=transp,stiff_overshoot_rejected=True,multirow_shape_rejected=4)
print(json.dumps(out,indent=2))
