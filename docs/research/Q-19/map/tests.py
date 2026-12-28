import unittest,hashlib,gzip,json,math
from pathlib import Path
import numpy as np
from transport import mass_flat,mass_mixed,max_layer,finite_pair,diffusion,run,RV
from phoenix import key,hours
D=Path(__file__).resolve().parent
def read(n):return json.loads((D/n).read_text())
def fixture():return json.loads(gzip.decompress((D/'phoenix-met.json.gz').read_bytes()))
class Tests(unittest.TestCase):
 def test_local_pressure_mass_and_scale_height(self):
  self.assertAlmostEqual(mass_flat(1,220,1),1/(RV*220),15)
  self.assertLess(mass_mixed(1,220,1),mass_flat(1,220,1))
  self.assertAlmostEqual(mass_mixed(1,220,math.inf),.1120413156425,11)
  for m in [.015,.05]:self.assertAlmostEqual(mass_mixed(1,220,max_layer(1,220,m)),m,13)
  self.assertIsNone(max_layer(1,220,.2))
  self.assertAlmostEqual(mass_flat(.01,220,100),mass_flat(.01,220,1)*100)
 def test_closed_pair_no_negative_and_equilibrium(self):
  for m1,m2 in [(1.,0.),(0.,2.),(7.,7.)]:
   for b1,b2 in [(1.,10.),(10.,1.),(1.,99.)]:
    a,b=finite_pair(m1,m2,b1,b2,3600.,10**8)
    self.assertGreaterEqual(a,0);self.assertGreaterEqual(b,0);self.assertAlmostEqual(a+b,m1+m2,13)
    self.assertAlmostEqual(a/b1,b/b2,14)
  a,b=finite_pair(.02,.001,1,1,1e3,0);self.assertEqual((a,b),(.02,.001))
  self.assertEqual(finite_pair(.1,1.,1.,10.,3600.,600.),(.1,1.))
 def test_diffusion_correct_limits(self):
  lo,hi=diffusion(750,200);self.assertGreater(hi,lo);self.assertAlmostEqual(diffusion(375,200)[1],hi*2,15)
  self.assertGreater(diffusion(750,250)[1],hi)
  self.assertRaises(ValueError,diffusion,0,200)
 def test_native_meteorology_and_qc(self):
  raw=gzip.decompress((D/'phoenix-met.json.gz').read_bytes());self.assertEqual(hashlib.sha256(raw).hexdigest(),'6b00f6a8ad5c836c5cd35b7d5f45f4fffb6b7449a1d09b4bc02ccb2dff112ab4')
  p=fixture();r=p['rows'];self.assertEqual(len(r),4271);self.assertEqual(len({(v['sol'],v['bin'])for v in r}),4271)
  self.assertEqual(sum(v['windMS'] is not None for v in r),294);self.assertEqual(sum(v['airK']is not None for v in r),4266)
  self.assertTrue(all(v['groundK'] is None and v['pPaUncorrected'] for v in r))
  self.assertLess(p['utcVsMeanSolarTimeMaxMismatchSec'],1.01)
  self.assertEqual(key(100+1.0189),(101,1)); self.assertEqual(key(100+1.001),(101,0))
  self.assertAlmostEqual(hours('0.45'),hours('10:47:60'),10)
  p=read('pressure-check.json')
  self.assertEqual(p['allPa']['n'],897);self.assertLess(abs(p['allPa']['median']),.05);self.assertGreater(abs(p['allPa']['min']),1)
 def test_transport_fixture_and_solar_distinct(self):
  a=run(fixture());self.assertEqual(a,read('transport.json'))
  for r in a['finiteTransportNull']:self.assertLess(abs(r['residualKgM2']),1e-14)
  ss=read('solar-context.json')['groups']
  self.assertEqual(sum(x['bins']for x in ss),4271);self.assertIsNone(next(x for x in ss if x['phase']=='sunBelowMinus3deg')['wind'])
  self.assertEqual(next(x for x in ss if x['phase']=='sunBelowMinus3deg')['bins'],12)
if __name__=='__main__':unittest.main()
