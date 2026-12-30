from model import *
m,z,q,s,*_=setup()
bad=[dict(h=-1.),dict(h=float('nan')),dict(k=-1.),dict(settle=float('inf'))]
for kw in bad:
 try:source(q,s,z,m,p,**(dict(h=0.)|kw))
 except ValueError:pass
 else:raise AssertionError(kw)
for kw in (dict(seconds=-1.),dict(dt=0.),dict(seconds=float('nan')),dict(k=float('inf')),dict(settle=-1.)):
 try:run(**kw)
 except ValueError:pass
 else:raise AssertionError(kw)
assert run(seconds=0.)['stats']['stages']==0
print('9 invalid direct controls rejected; zero duration accepted')
