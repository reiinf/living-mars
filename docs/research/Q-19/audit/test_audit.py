import math,unittest
from score_audit import metrics,support
class Test(unittest.TestCase):
 def test_equal_sol_not_row(self):
  rows=[{'sol':1,'observedP':1.,'observedVMR':100.,'pError':.1}]*10+[{'sol':2,'observedP':1.,'observedVMR':100.,'pError':.1}];c={'p':[1.]*10+[math.e], 'vmr':[100.]*10+[200.]}
  m=metrics(rows,c,list(range(11)));self.assertAlmostEqual(m['logRMSEEqualSol'],math.sqrt(.5));self.assertEqual(m['sols'],2);self.assertEqual(m['rows'],11)
 def test_zero_no_favorable_drop(self):
  r=[{'sol':1,'observedP':.1,'observedVMR':None,'pError':.01},{'sol':2,'observedP':.1,'observedVMR':None,'pError':.01}];c={'p':[0,.1],'vmr':[0,100]}
  m=metrics(r,c,[0,1]);self.assertEqual(m['nonPositivePrediction'],1);self.assertIsNone(m['logRMSEEqualSol']);self.assertAlmostEqual(m['pMAEPa'],.05)
 def test_strict_proxy_forbidden(self):
  r=[{'type':'air-as-skin-proxy','strict':False,'pPa':750}];c={'p':[.075],'vmr':[100],'marks':[3],'segment':[1],'phaseUse':[[0,.01,50,5]]}
  with self.assertRaises(AssertionError):support(r,c)
 def test_opening_no_score(self):
  r=[{'type':'air-as-skin-proxy','strict':False,'pPa':750}];c={'p':[None],'vmr':[None],'marks':[0],'segment':[None],'phaseUse':[None]};self.assertIsNone(support(r,c));c['p']=[.075]
  with self.assertRaises(AssertionError):support(r,c)
if __name__=='__main__':unittest.main()
