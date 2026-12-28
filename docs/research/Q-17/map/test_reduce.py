#!/usr/bin/env python3
"""Synthetic invariants independent of source fixture, runnable without network (requires NumPy)."""
import math, unittest, numpy as np
from reduce import stat, section, weights
from terrain import normals, direct_ratio
class Tests(unittest.TestCase):
 def test_spherical_weights_telescope(self):
  for n in (1,2,8,16,20):
   self.assertAlmostEqual(float(np.sum(weights(n))),math.sin(math.radians(-50))-math.sin(math.radians(-60)),14)
 def test_0360_east_not_west(self):
  # Input file west=-180; output west=0. Distinct directional + lat ramp.
  x=np.arange(360)[None,:]+1000*np.arange(10)[:,None]
  for e,first in [(0,180),(150,330),(180,0),(330,150)]:
   self.assertEqual(section(x,-55,e,1)[0,0],first);self.assertEqual(section(x,-60,e,1)[0,0],5000+first)
   self.assertEqual(section(x,-55,e,1).shape,(5,30))
 def test_zero_weight_and_filled_values_do_not_change_measurements(self):
  v=np.array([[140.,1010.],[280.,440.]]);w=np.array([[1.],[2.]]);good=np.array([[True,False],[True,False]])
  b=stat(v,w,good);self.assertAlmostEqual(b['coverage'],.5);self.assertAlmostEqual(b['mean'],700/3);self.assertEqual(b['p10p50p90'],[140.,280.,280.]);v[~good]=-9999
  self.assertEqual(b,stat(v,w,good));self.assertIsNone(stat(v,w,good&False)['mean'])
 def test_pressure_not_exp_mean_z(self):
  h=np.array([[-3000.,3000.]]);w=np.array([[1.]])
  B=stat(np.exp(-h/10300.),w)['mean'];self.assertGreater(B,np.exp(-stat(h,w)['mean']/10300.))
  self.assertAlmostEqual(stat(np.exp(-h/10300.)/B,w)['mean'],1,14)
  zz=h*0+25;self.assertTrue(np.allclose(np.exp(-zz/10300.)/stat(np.exp(-zz/10300.),w)['mean'],1))
 def test_flat_and_grade_noon_and_mask(self):
  l=np.deg2rad(np.array([[-55.]]));z=np.ones((3,8));ct=np.ones((3,8),int)
  e,n,g=normals(z,ct,l,.01);self.assertTrue(g.all())
  for d in (0,-25.19,25.19):
   r,k=direct_ratio(e,n,l,d,128);self.assertTrue(k.all());self.assertTrue(np.allclose(r,1,rtol=1e-14))
  # High terrain north => normal points south; at S55 northern winter sun is low and loses projected beam.
  z[0,:]=1000.;z[2,:]=-1000.;e,n,_=normals(z,ct,l,.01)
  self.assertTrue((n>0).all());rr,_=direct_ratio(e,n,l,25.19,128);self.assertTrue((rr<1).all())
  ct[1,0]=0;_,_,g=normals(z,ct,l,.01);self.assertEqual(list(g[0,:3]),[False,False,True]);self.assertFalse(g[0,-1])
if __name__=='__main__':unittest.main()
