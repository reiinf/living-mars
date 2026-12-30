"""Regression for nonfinite/negative integration duration."""
import column as c
q,s,z=c.init()
for seconds in [float('nan'),float('inf'),-1]:
    try:c.run(q,s,z,seconds=seconds)
    except ValueError:pass
    else:raise AssertionError('duration guard')
print('3 invalid durations rejected')
