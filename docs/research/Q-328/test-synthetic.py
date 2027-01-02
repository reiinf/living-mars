#!/usr/bin/env python3
"""Synthetic geometry/coverage/refusal controls for Q328; not independent scientific evidence."""
import hashlib
from pathlib import Path
import numpy as np
import compare as c
p=Path(__file__).parent
assert hashlib.sha256((p/'PROTOCOL.md').read_bytes()).hexdigest()=='b819e5796f7d37982a989e786df19cbd4969556347a3b0e73708ea9519754afe'
assert hashlib.sha256((p/'pilorget-positive.json').read_bytes()).hexdigest()=='c693064a6674cd99ade3246c93ba89d7b75f95a34d8b9a91d5807477e824c136'
ls=np.arange(.5,360);ice=np.zeros((360,36));ice[100:150,0]=1;ice[100:150,1]=1
assert c.window(ls,ice,[0],160,170)['zeroAfterPeak']
ice[159,0]=1e-14 # exact zero criterion must not use a rounded nonzero endpoint
assert not c.window(ls,ice,[0],160,170)['allExactZero']
assert c.window(ls,ice,[1],160,170)['allExactZero']
assert not c.window(ls,ice,[0,1],160,170)['allExactZero']
assert c.window(ls,ice,[0],20,30)['allExactZero'] and not c.window(ls,ice,[0],20,30)['zeroAfterPeak']
ph,ix=c.nodes(ls,355,365);assert ph[0]==354.5 and ph[-1]==365.5 and 0 in ix
assert len(ix)==12
a=c.episodes(ls,ice[:,0]);assert a[2]['firstZeroLs']==160.5 and a[1]['nextPositiveLs']==159.5
x={'nSubcells':30,'supportFraction':.05,'pMean':.5};assert c.strong(x)
for k,v in [('nSubcells',29),('supportFraction',.0499),('pMean',.4999),('pMean',None)]:
 assert not c.strong({**x,k:v})
assert not c.strong(None) and not c.observed(None)
assert c.ring_index(-60)==6 and c.ring_index(-55)==7
from itertools import product
rows={}
def row(lat,k,lon,qual=False):
 return {'lat0':lat,'lat1':lat+5,'Ls0':k,'Ls1':k+10,'lon0E':lon,'lon1E':lon+30,'localHour':15,'nPossibleSubcells':150,'nSubcells':35 if qual else 0,'nValid':40 if qual else 0,'nSampled':100,'supportFraction':.4 if qual else 0.,'pMean':.7 if qual else None}
a=[row(l,k,n,(l,k,n) in [(-60,160,0),(-60,170,0)]) for l,k,n in product((-60,-55),range(0,360,10),range(0,360,30))]
v=c.validate(a,range(0,360,10))
try:c.validate(a[:-1],range(0,360,10))
except AssertionError:pass
else:raise AssertionError('missing rows silently accepted')
try:c.validate(a+[a[0]],range(0,360,10))
except AssertionError:pass
else:raise AssertionError('duplicate rows silently accepted')
ice[100:150,6:8]=2
r=c.aggregate(ls,ice,v,{})
assert len(r['strongExpandedZeroSectors'])==2 and len(r['consecutiveSameSectorPairs'])==1 and not r['consecutiveSameSectorPairs'][0]['bothBinsNativeStrong']
# At the latitude boundary, a positive stock on either neighboring belt defeats exact-zero falsification.
sites={'sites':[{'name':'Boundary','lat':-85,'lonE':0,'points':[{'Ls':160}],'context':'synthetic'}]}
ref={'sites':[{'name':'Boundary','lat':-85,'lon':0}]}
b=c.spectrum(ls,ice,sites,ref)[0]
assert len(b['possibleBandRanges'])==2 and not b['points'][0]['nominal']['allExactZero']
print('PASS: phase-window bracketing, exact-zero not tolerance, wrapped phase, latitude-boundary and missing/duplicate support, consecutive bins; synthetic only.')
