import unittest, math
import numpy as np
from score import interp_locator,sample,mcs_brightness,sample_brightness,DAY,SOL,C316
class MatchTests(unittest.TestCase):
 def setUp(self):self.ls=np.arange(360.)+.5
 def test_clock(self):
  for ix in [0,5,11,12,23]:
   for time in [2.4,6.1,14.4,23.985,0.01]:
    q=interp_locator(100.2,ix,time,self.ls)
    self.assertIsNotNone(q)
    p,z,f,e,tt,ll=q
    self.assertLessEqual(e,1)
    actual=24*(tt*DAY/SOL+(ix%12+.5)/12)
    self.assertAlmostEqual((actual-time+12)%24-12,0,places=9)
    self.assertLessEqual(z[0]-p[0],1)
    self.assertEqual((p[2]+1)%24,z[2])
 def test_shape_cross_day(self):
  seen=set()
  for ix in range(24):
   for t in range(24):
    q=interp_locator(75.25,ix,t+.4,self.ls)
    seen.add(q[1][0]-q[0][0])
  self.assertEqual(seen,{0,1})
 def test_missing_not_zero(self):
  a=np.zeros((360,24,24))
  q=interp_locator(122.9,0,11.3,self.ls);self.assertIsNone(sample(a,q))
  a[q[0]]=150;a[q[1]]=210
  self.assertGreater(sample(a,q),150)
  self.assertLess(sample(a,q),210)
 def test_gray_emissivity_is_not_kinetic(self):
  for t in [150,180,270]:
   self.assertAlmostEqual(mcs_brightness(t,1),t)
   self.assertLess(mcs_brightness(t,.95),t)
   self.assertAlmostEqual(math.expm1(C316/t)/math.expm1(C316/mcs_brightness(t,.95)),.95)
 def test_mixed_interpolation_is_radiance(self):
  a=np.zeros((360,24,24));q=interp_locator(122.9,0,11.5,self.ls);a[q[0]]=150;a[q[1]]=300
  self.assertGreater(sample_brightness(a,q,'MCS'),sample(a,q))
  self.assertGreater(sample_brightness(a,q,'TES'),sample(a,q))
if __name__=='__main__':unittest.main()
