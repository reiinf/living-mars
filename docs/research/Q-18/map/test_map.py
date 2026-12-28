"""Numerical and actual fixture checks, no internet."""
import unittest,json,math,hashlib
from pathlib import Path
import numpy as np
from substrate import summary
from swim import xweights,yweights,stats,merged
from constraints import run
HERE=Path(__file__).resolve().parent
def read(n):return json.loads((HERE/n).read_text())
class Substrate(unittest.TestCase):
 def test_registered_map_and_masks(self):
  p=read('substrate.json');rr=p['sectors']
  self.assertEqual(len(rr),24);self.assertEqual(len(set(x['id'] for x in rr)),24)
  for s in rr:
   a=s['pq19'];self.assertIsNone(s['dryVeneerDepthM'])
   self.assertAlmostEqual(a['supportFraction']+a['unknownFraction']+a['censoredFraction'],1,12)
   self.assertAlmostEqual(sum(b['areaFraction'] for b in a['bins']),a['supportFraction'],12)
   self.assertEqual(sum(b['n'] for b in a['bins']),a['cells'])
   self.assertEqual(a['depthThresholds']['0.12']['validAreaBelowFraction'],0)
   for b in a['bins']:
    self.assertTrue(b['depthEdgesM'][0]<=b['depthM']<=b['depthEdgesM'][1]);self.assertTrue(b['inertiaEdges'][0]<=b['upperInertia']<=b['inertiaEdges'][1])
   if not a['cells']:self.assertIsNone(a['depthQuantilesM'])
  for b in p['bands']:
   sl=[s['pq19'] for s in rr if s['lat']==b['lat']]
   for k in ('supportFraction','unknownFraction','censoredFraction'):self.assertAlmostEqual(b[k],sum(s[k] for s in sl)/12,12)
 def test_toy_no_data_bound_and_exact_fraction(self):
  d=np.array([[.8,-32768.,.1],[.5,.4,.7]])
  t=np.array([[200.,-32768.,249.],[250.,450.,451.]])
  w=np.array([[1.],[2.]])
  v=summary(d,t,w)
  self.assertAlmostEqual(v['unknownFraction'],1/9);self.assertAlmostEqual(v['censoredFraction'],3/9)
  self.assertAlmostEqual(v['supportFraction'],5/9);self.assertAlmostEqual(v['depthThresholds']['0.12']['validAreaBelowFraction'],1/9)
 def test_seam_preserves_exact_spherical_area(self):
  # Raster wrapped with .07° overlap; half-open clipping must tile exactly one sphere circuit.
  x=np.linspace(-180.07,179.98,7201); y=np.linspace(-50,-60,201)
  for keep in ([x[0],x[0]+360],[x[-1]-360,x[-1]]):
   for j in [0,150,180,330]:
    self.assertAlmostEqual(xweights(x,j,j+30,keep).sum(),math.pi/6,13)
   self.assertAlmostEqual(sum(xweights(x,j,j+30,keep).sum() for j in range(0,360,30)),2*math.pi,12)
  self.assertAlmostEqual(yweights(y,-60,-55).sum(),math.sin(math.radians(-55))-math.sin(math.radians(-60)),13)
 def test_swim_mask_both_scales(self):
  a=np.array([[-1.,0.,1.,-3.4e38,.5]]);w=np.ones_like(a); m=(a>=-1)&(a<=1);s=merged([stats(a,w,m)],5)
  self.assertEqual(s['areaFraction'],.8);self.assertEqual(s['negativeAreaFraction'],.2);self.assertEqual(s['zeroAreaFraction'],.2);self.assertEqual(s['positiveAreaFraction'],.4);self.assertEqual(s['unitScoreAreaFraction'],.2)
  self.assertAlmostEqual(s['meanScore'],.125)
 def test_native_swim_coverage_and_pq_overlap(self):
  p=read('substrate.json')['sectors'];r=read('swim.json')['sectors']
  for s,src in zip(r,p,strict=True):
   self.assertEqual(s['id'],src['id'])
   for k in ('N','T'):
    a=s[k]['all'];self.assertAlmostEqual(a['areaFraction'],1,12);self.assertAlmostEqual(a['negativeAreaFraction']+a['zeroAreaFraction']+a['positiveAreaFraction'],a['areaFraction'],12)
    self.assertLess(abs(a['meanScore']-s[k]['alternateSeamMean']),.000051)
   a,b=[s['NByPQ19Support'][q] for q in ['pq19Supported','pq19Unsupported']]
   self.assertAlmostEqual(a['areaFraction'],src['pq19']['supportFraction'],12)
   self.assertAlmostEqual(a['areaFraction']+b['areaFraction'],1,12)
   self.assertAlmostEqual(a['unitScoreAreaFraction']+b['unitScoreAreaFraction'],s['N']['all']['unitScoreAreaFraction'],12)
 def test_primary_analog_is_not_depth_measurement(self):
  t=read('constraints.json')
  self.assertEqual(t,run(read('substrate.json')['sectors']))
  self.assertIsNone(t['identifiability']['dryVeneerDepthRangeM'])
  self.assertGreater(t['iceScarpComparisons'][1]['crossMethodDepthRatio'],4)
if __name__=='__main__':unittest.main()
