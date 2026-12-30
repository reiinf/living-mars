from model import *
q,s,z=init_new(3000.,265.,1.);base=dict(q=q,s=s,zfixed=z,zt=0.,seconds=0.,dt=600.,controls=dict(CONTROLS))
bad=[dict(seconds=-1.),dict(seconds=float('nan')),dict(dt=0.),dict(dt=float('inf')),dict(zt=float('nan')),dict(zfixed=np.array([0.])),dict(zfixed=np.array([1.,2.])),dict(zfixed=np.array([0.,-2.])),dict(controls=dict(CONTROLS,cooling=1.)),dict(controls=dict(CONTROLS,k=-1.)),dict(controls=dict(CONTROLS,x=0.))]
for over in bad:
 try:instance(**(base|over))
 except ValueError:pass
 else:raise AssertionError(over)
assert instance(**base)['steps']==0
print(f'{len(bad)} invalid local calls rejected; zero duration accepted')
