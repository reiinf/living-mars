"""Cheap public local step guard tests; no new heavy scenario."""
from model import instance,CONTROLS
base=dict(dry=3000.,T=265.,W=1.,zt=0.,form='two',seconds=0.,dt=300.,controls=dict(CONTROLS),seed=False)
bad=[
 dict(seconds=-1.),dict(seconds=float('nan')),dict(dt=0.),dict(dt=float('nan')),dict(dt=float('inf')),
 dict(dry=0.),dict(W=-1.),dict(zt=float('nan')),dict(T=150.),
 dict(controls=dict(CONTROLS,foo=0.)),dict(controls=dict(CONTROLS,k=float('inf'))),
 dict(controls=dict(CONTROLS,k=-1.)),dict(controls=dict(CONTROLS,cooling=1.))]
for override in bad:
 try:instance(**(base|override))
 except ValueError:pass
 else:raise AssertionError(override)
q=instance(**base);assert q['steps']==0
print(f'{len(bad)} invalid direct local calls rejected; valid zero-duration accepted')
