import unittest
from score import score_case,window_metrics,robust_sub
class ScoringTests(unittest.TestCase):
 def setUp(self):
  self.rows=[dict(site='Jezero',sol=1,lt=18+i,observedP=.1+(i>=3)*-.03,pError=.01,observedVMR=100,authorVMR=None,authorVMRError=None,obsRHiceGround=None,type='air-as-skin-proxy',tSkin=220,tSkinError=None)for i in range(6)]
 def test_equal_sol_weight_and_no_fake_zero_log(self):
  rows=self.rows+[dict(self.rows[0],sol=2,observedP=.2)]
  p=[0]+[.09]*5+[.2];a=score_case(rows,p,[100]*7,list(range(7)))
  self.assertEqual(a['N'],7);self.assertEqual(a['sols'],2);self.assertEqual(a['invalidLogN'],1);self.assertIsNone(a['equalSolLogRMSE'])
 def test_proxy_never_claimed_ground_subsat(self):
  r=window_metrics(self.rows,[.1]*3+[.05]*3,list(range(6)))['evening']
  self.assertEqual(r['pairedSolN'],1);self.assertEqual(r['actualGroundSubsatN'],0);self.assertEqual(r['directionFraction'],1);self.assertEqual(r['robustSubsatKnownErrorsN'],0)
 def test_robust_subsat_missing_uncertainty(self):
  row=dict(self.rows[0],type='measured-skin');self.assertFalse(robust_sub(row));row['tSkinError']=1;self.assertTrue(robust_sub(row))
if __name__=='__main__':unittest.main()
