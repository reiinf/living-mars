#!/usr/bin/env python3
import math,json
import numpy as np
from run import N,M,cuts,states,solve,V,HERE
checks=0
for q in np.linspace(0,1,51):
    st=states(float(q),17)
    for a in st.values():
        assert abs(sum(a)*V/M-q*V)<1e-14
        assert abs(sum(1-a)*V/M-(1-q)*V)<1e-14
        assert min(a)>=0 and max(a)<=1;checks+=3
    assert abs(solve(st['uniform'])['G_over_G0']-q*q)<1e-10
    area=[st['transverse_baffle'][c[0]] for c in cuts]
    target=0 if min(area)<1e-12 else (N-1)/sum(v**-2 for v in area)
    assert abs(solve(st['transverse_baffle'])['G_over_G0']-target)<1e-10
    amount=q*M
    whole=math.floor((amount+1e-10)/(N-1))
    remainder=amount-whole*(N-1)
    partial=max(0.,remainder-(N-2))
    bonus=0. if partial<1e-12 else (N-1)/(N-2+partial**-2)
    target=min(1.,(whole+bonus)/N**2)
    assert abs(solve(st['longitudinal_corridors'])['G_over_G0']-target)<1e-10;checks+=3
for name in ('uniform','transverse_baffle','longitudinal_corridors','random'):
    prev=0
    for q in np.linspace(0,1,21):
        g=solve(states(float(q),99)[name])['G_over_G0']
        assert g>=prev-1e-10;prev=g;checks+=1
r=json.loads((HERE/'results.json').read_text())
assert len(r['zhang_conditional'])==12
assert all(x['inside'] for x in r['zhang_conditional'])
assert all(x['observed_dry_k_ratio']<x['random']['min'] and x['observed_dry_k_ratio']<x['scenarios']['uniform'] for x in r['zhang_conditional'][6:])
print(f'PASS {checks} independent volume, series, corridor, and monotonic controls; empirical split verified.')
