import unittest,math
from identifiability import sat_ice,frostpoint,vmr_ppm,slab_mass,from_mass,dynamic,build
class Test(unittest.TestCase):
 def test_frost(self):self.assertAlmostEqual(sat_ice(273.16),611.657,places=1);self.assertLess(sat_ice(180),sat_ice(200));self.assertAlmostEqual(frostpoint(sat_ice(190)),190)
 def test_units(self):self.assertAlmostEqual(vmr_ppm(.075,750),100);self.assertAlmostEqual(slab_mass(.1,200,10),1.083368e-5,places=10);self.assertAlmostEqual(from_mass(slab_mass(.1,200,10),200,10),.1)
 def test_scaling(self):
  b=build();self.assertEqual(len(b['dynamic']),4);self.assertLess(max(v['maxPressureDifferencePa'] for v in b['dynamic']),1e-11)
 def test_finite(self):
  for s in [.1,1,10,100]:
   x,o,e=dynamic(s);self.assertLess(e,1e-12);self.assertTrue(all(min(v[1:5])>=0 for v in x))
 def test_invalid(self):
  for t in [0,109,274,300]:
   with self.assertRaises(ValueError):sat_ice(t)
if __name__=='__main__':unittest.main()
