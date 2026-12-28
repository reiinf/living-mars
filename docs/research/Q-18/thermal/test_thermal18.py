import os,sys,unittest,math,cmath,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
import thermal18 as t
class LayeredThermalTests(unittest.TestCase):
 def setUp(self):self.ref=[250.,1e6,.12,800.]
 def test_homogeneous_and_limits(self):
    for w in t.FREQ.values():
       for d in (.001,.01,.1,1):
          self.assertLess(abs(t.down([250.,1e6,d,250.],w)-250*cmath.sqrt(1j*w)),1e-12)
       self.assertLess(abs(t.down([250.,1e6,1e-12,800.],w)-800*cmath.sqrt(1j*w)),1e-8)
       self.assertLess(abs(t.down([250.,1e6,1e5,800.],w)-250*cmath.sqrt(1j*w)),1e-8)
 def test_analytic_fv(self):
    for x in t.verification():
       self.assertLess(x['complexRelativeError'],.02 if x['n']==192 else .006)
 def test_scaling_null_any_frequency(self):
    p=self.ref
    for cv in (.55e6,.75e6,1e6,1.25e6,1.55e6):
       v=[p[0],cv,p[1]*p[2]/cv,p[3]]
       self.assertAlmostEqual(v[1]*v[2],p[1]*p[2],places=8)
       for w in [10**x for x in range(-10,-2)]:
          self.assertLess(abs(t.down(v,w)-t.down(p,w)),1e-11)
    r=t.equal_family(self.ref)
    self.assertLess(max(v['surfaceMaxAbsDeltaK'] for v in r),1e-10)
    self.assertGreater(r[0]['probeAt5cmSol']['ampK']-r[-1]['probeAt5cmSol']['ampK'],8)
 def test_two_local_times_and_jacobian(self):
    q=t.jacob(self.ref)
    self.assertEqual(q['twoOppositeLocalTimes']['rank'],1)
    self.assertEqual(q['twoAmplitudeOnly']['rank'],2)
    self.assertEqual(q['complexSolAndYear']['rank'],3)
    self.assertEqual(q['threeComplex']['rank'],3)
    self.assertLess(max(v['maxNumericalNullAbsK']for v in q.values()),1e-8)
 def test_synthetic_depth_not_identified(self):
    r=t.scan(self.ref)
    self.assertEqual(2550,r['n'])
    self.assertEqual([.01,.48],r['acceptance']['2.0']['allThree']['dMRange'])
    self.assertEqual(7,r['acceptance']['0.3']['allThree']['count'])
    self.assertEqual([.06,.24],r['acceptance']['0.3']['allThree']['dMRange'])
    self.assertGreaterEqual(r['possibleExactMatchWithDifferentUnknownBoundary']['max5WAllHarmonics']['count'],100)
 def test_mapped_proxy_distinct_and_radiance(self):
    self.assertLess(t.apparent([250,1e6,.01,800],architecture='q17')[0],150)
    self.assertAlmostEqual(t.apparent([250,1e6,.48,800],architecture='q17')[0],250,places=4)
    for z in t.radiance()[:-1]:
      self.assertLessEqual(z['brightnessK'],z['Ts']+1e-10)
    q=t.boundary_examples(self.ref)['correctionThatWouldMimicReference']
    self.assertLess(q['year']['neededFAbsWm2'],.5)
 def test_nonlinear_exact_capacities(self):
    r=json.loads((t.HERE/'nonlinear.json').read_text())
    for z in r['cases']:
      self.assertLess(z['openEnergyMaxDifferenceJm2'],1e-5)
      self.assertLess(z['maxDeltaSkinK'],1e-8);self.assertLess(z['maxDeltaMassKgM2'],1e-8);self.assertLess(z['maxStepClosureJm2'],1e-5)
    self.assertGreater(max(z['controlGrossDepositKgM2']for z in r['cases']),1)
 def test_actual_bank_proxy(self):
    r=json.loads((t.HERE/'bank_screen.json').read_text());self.assertEqual(46,len(r['rows']))
    c={x['name']:x['dryTemperatureK']['180'] for x in r['rows']}
    self.assertEqual(0,c['L1_B800']['rawObservationProxy']['nWithin20'])
    self.assertEqual(24,c['Q17C3']['rawObservationProxy']['nWithin20'])
    self.assertGreater(c['L1_B800']['rawObservationProxy']['ratioMin'],1.5)
 def test_record_reproduction(self):
    r=json.loads((t.HERE/'results.json').read_text())
    self.assertEqual(r['profileScreen'],t.scan(self.ref));self.assertEqual(r['jacobian'],t.jacob(self.ref))
if __name__=='__main__':unittest.main()
