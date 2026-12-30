"""Independent fail-closed domain tests; deliberately outside intended scenarios."""
from model import *
p=Parameters(rotation=0);m=Mesh(0);s=initial_surface(0,195,200,m,p,4e4,2e5);q=state(636/p.g,190,0,0,m,p)
checks={}
def reject(label,fn,expected,a=q,b=s):
 orig1=a.copy();orig2=b.copy()
 try:fn()
 except ValueError as ex:assert expected in str(ex);checks[label]=str(ex)
 else:raise AssertionError(label+' accepted')
 assert np.array_equal(a,orig1) and np.array_equal(b,orig2)
qhigh=state(63600/p.g,190,0,0,m,p)
reject('optical high pressure',lambda:run(qhigh,s,m,p,1,1,transport=False),'radiation outside tabulated domain',qhigh,s)
shot=s.copy();shot[:,1]=4e4*280
reject('warm surface',lambda:run(q,shot,m,p,1,1),'ice/deep domain',q,shot)
reject('wrong shape',lambda:exchange(q,s[:-1],m,p,1,4e4,2e5,0,0),'shape')
reject('unaccounted drag',lambda:run(q,s,m,replace(p,drag=.001),1,1),'no drag')
reject('unknown LW mode',lambda:run(q,s,m,p,1,1,cfg={'lw':'typo'}),'radiation cfg mismatch')
reject('unknown SW mode',lambda:run(q,s,m,p,1,1,cfg={'sw':'typo'}),'radiation cfg mismatch')
print(json.dumps(checks,indent=2))
