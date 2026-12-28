import unittest
from match import unwrapped,season_time,sector,plan,sample,DAY,SOL
class Test(unittest.TestCase):
 def test_unwrap(self):self.assertEqual(unwrapped([358,359,1,3]),[358,359,361,363]);self.assertAlmostEqual(season_time([358,359,361,363],0),2)
 def test_edges(self):
  L=[29+x for x in range(360)]; L=unwrapped([x%360 for x in L]);self.assertAlmostEqual(season_time(L,29),.5);self.assertAlmostEqual(season_time(L,28),359.5)
 def test_lon(self):
  self.assertEqual(sector({'lat0':-55,'lon0E':330}),23)
 def test_plan_actual_phase(self):
  L=[.5+i for i in range(360)];r={'lat0':-55,'lon0E':330,'LsMean':31.2,'LtMean':23.9};v=plan(L,r)[0];self.assertAlmostEqual(v[2],.9,places=7);self.assertLess(v[0],.52)
  for g in v[1]:self.assertTrue(all(0<=a<360*576 for a in g))
 def test_sample(self):
  options=[(.1,[[1],[2]],.2,0),(.9,[[2],[3]],.1,1)]
  self.assertAlmostEqual(sample({'a':[0,12000,13000,14000],'b':[0,14000,15000,16000]},options)['pred']['a'],122.)
  # Candidate-dependent support unavailable; second pair is common, not independent cherry-picking.
  self.assertAlmostEqual(sample({'a':[0,0,13000,14000],'b':[0,14000,15000,16000]},options)['pred']['a'],131.)
if __name__=='__main__':unittest.main()
