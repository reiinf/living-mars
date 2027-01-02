#!/usr/bin/env python3
"""Small synthetic structural checks and frozen output controls; not physical validation."""
from pathlib import Path
import json
import numpy as np
import ledger as l
q=Path(__file__).parent
# Two simultaneous opposite changes plus a later reversal: integrated regional net cannot
# recover gross even at endpoints. Endpoint-resolved lower bounds differ from total net.
b=np.array([6,7]);d=np.zeros((2,36));d[0,6]=2;d[0,7]=-3;d[1,6]=-2;d[1,7]=3
dep,sub=l.gross_lower(d,b)
assert dep>0 and abs(dep-sub)<.002
assert abs((dep-sub)-l.cum(d.sum(axis=0)[b],b))<.002
assert np.isclose(dep,l.A*(2*l.W[6]+3*l.W[7]))
# Units and sign: for an artificial closed two-zone exchange total(c+m) is conserved
# even while ice grows solely in one region; the other region's total falls by the same kg.
c=np.zeros((2,36));m=np.zeros_like(c)
c[0,8]=100.;c[1,8]=100.-20*l.W[7]/l.W[8];m[1,7]=20.
net_import=np.diff((c+m)@l.W)*l.A
assert abs(net_import[0])<1.
assert np.isclose((c+m)[1,7]*l.W[7]*l.A,20*l.W[7]*l.A)
r=json.loads((q/'results.json').read_text());ctl=r['controls']
assert ctl['protocolSha256']=='b7ac42cd4fe960548fa418f8c1b03472dd49db91b2b15041ff29256b09d90800'
assert len(ctl['excludedNonchronologicalSortedPairLs'])==1 and ctl['excludedNonchronologicalSortedPairLs'][0][0]==251
assert max(s['actualLs'] for s in r['phaseAnchors'])<251
assert abs(ctl['wholeSelectedSeasonEnergyResidualJm2'])<.02 and ctl['maxAdjacentChronologicalGlobalEnergyResidualJm2']<1e-4
assert ctl['archiveMassMaxResidualKgM2']<1e-8
for z in r['regions']:
    for a in z['intervals']:
        assert a['endpointResolvedDepositionLowerBound_kg']>=0 and a['endpointResolvedSublimationLowerBound_kg']>=0
        assert np.isclose(a['netIce_kg'],a['endpointResolvedDepositionLowerBound_kg']-a['endpointResolvedSublimationLowerBound_kg'],rtol=0,atol=100)
        assert np.isclose(a['netIce_kg'],a['netHorizontalCO2Import_kg']-a['deltaGasCO2_kg'],rtol=0,atol=100)
        assert np.isclose(a['deltaTotalEnthalpy_J'],a['deltaAirSensible_J']+a['deltaSubstrateSensible_J']+a['deltaIceStoredEnthalpy_J'],rtol=1e-10,atol=1e7)
for a in r['crossBoundaryNetMass']:
    assert a['crossInterfaceResidual_kg']<100 and a['globalHorizontalResidual_kg']<l.A*1e-8
assert r['observationalDecision'].startswith('NOT EVALUATED')
print('PASS: net-vs-gross, weighted synthetic exchange, chronology, phase/air conservation, enthalpy decomposition, source-gate refusal.')
